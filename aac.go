// Package aac implements an AAC audio decoder.
package aac

import (
	"errors"
	"slices"
)

var (
	// ErrInvalid is returned for a malformed stream.
	ErrInvalid = errors.New("aac: invalid data")

	// ErrUnsupported is returned for a well-formed stream this package cannot decode.
	ErrUnsupported = errors.New("aac: unsupported feature")
)

const (
	elemSCE = iota
	elemCPE
	elemCCE
	elemLFE
	elemDSE
	elemPCE
	elemFIL
	elemEND
)

const (
	extSBR    = 13
	extSBRCRC = 14
)

type slot struct {
	kind int
	tag  int
	ch   [2]int
}

type channel struct {
	spec    [1024]float32
	overlap [1024]float32
	out     [1024]float32
	sbrOut  [2048]float32
	shape   int

	info       icsInfo
	tnsPresent bool
	tns        tnsData
	kind       int
	tag        int
	side       int
}

const pnsSeed = 0x1f2e3d4c

// Decoder decodes AAC access units to PCM.
type Decoder struct {
	cfg        Config
	sbrHeaders int
	sfIndex    int

	slots []slot
	used  []bool
	chans []channel
	done  []bool

	ics    [2]ics
	msUsed [8][64]bool

	cces    []*cce
	ncce    int
	cceSeen uint16
	cceChan [16]*channel

	sbrOn   bool
	psOn    bool
	coreCh  int
	sbrDown bool
	sbr     []*sbrState

	frame int
	set   *frameSet
	long  *imdct
	short *imdct
	buf   [2048]float32
	tmp   [256]float32
	rand  uint32
}

var defaultSlots = [15][]slot{
	1:  {{kind: elemSCE, ch: [2]int{0}}},
	2:  {{kind: elemCPE, ch: [2]int{0, 1}}},
	3:  {{kind: elemSCE, ch: [2]int{2}}, {kind: elemCPE, ch: [2]int{0, 1}}},
	4:  {{kind: elemSCE, ch: [2]int{2}}, {kind: elemCPE, ch: [2]int{0, 1}}, {kind: elemSCE, ch: [2]int{3}}},
	5:  {{kind: elemSCE, ch: [2]int{2}}, {kind: elemCPE, ch: [2]int{0, 1}}, {kind: elemCPE, ch: [2]int{3, 4}}},
	6:  {{kind: elemSCE, ch: [2]int{2}}, {kind: elemCPE, ch: [2]int{0, 1}}, {kind: elemCPE, ch: [2]int{4, 5}}, {kind: elemLFE, ch: [2]int{3}}},
	7:  {{kind: elemSCE, ch: [2]int{2}}, {kind: elemCPE, ch: [2]int{6, 7}}, {kind: elemCPE, ch: [2]int{0, 1}}, {kind: elemCPE, ch: [2]int{4, 5}}, {kind: elemLFE, ch: [2]int{3}}},
	11: {{kind: elemSCE, ch: [2]int{2}}, {kind: elemCPE, ch: [2]int{0, 1}}, {kind: elemCPE, ch: [2]int{4, 5}}, {kind: elemSCE, ch: [2]int{6}}, {kind: elemLFE, ch: [2]int{3}}},
	12: {{kind: elemSCE, ch: [2]int{2}}, {kind: elemCPE, ch: [2]int{0, 1}}, {kind: elemCPE, ch: [2]int{6, 7}}, {kind: elemCPE, ch: [2]int{4, 5}}, {kind: elemLFE, ch: [2]int{3}}},
	14: {{kind: elemSCE, ch: [2]int{2}}, {kind: elemCPE, ch: [2]int{0, 1}}, {kind: elemCPE, ch: [2]int{4, 5}}, {kind: elemLFE, ch: [2]int{3}}, {kind: elemCPE, ch: [2]int{6, 7}}},
}

// NewDecoder returns a decoder for the stream c describes.
func NewDecoder(c Config) (*Decoder, error) {
	switch {
	case c.SampleRate <= 0 || c.ChannelConfig < 0:
		return nil, ErrInvalid
	case c.ObjectType != aotLC:
		return nil, ErrUnsupported
	case c.ChannelConfig >= len(defaultSlots) || c.ChannelConfig != 0 && defaultSlots[c.ChannelConfig] == nil:
		return nil, ErrUnsupported
	}

	channels := configChannels[c.ChannelConfig]
	if c.pce != nil {
		channels = c.pce.channels()
	}

	switch {
	case c.PS && channels != 1:
		return nil, ErrUnsupported
	case c.SBR && c.ExtSampleRate != 2*c.SampleRate && c.ExtSampleRate != c.SampleRate:
		return nil, ErrUnsupported
	case c.FrameLength != 1024 && c.FrameLength != 960:
		return nil, ErrUnsupported
	}

	initHuff()
	initTables()

	d := &Decoder{
		cfg:     c,
		sfIndex: rateIndex(c.SampleRate),
		frame:   c.FrameLength,
		set:     frameSetFor(c.FrameLength),
		long:    newIMDCT(2*c.FrameLength, 1.0/(float64(c.FrameLength)*32768)),
		short:   newIMDCT(c.FrameLength/4, 1.0/(float64(c.FrameLength/8)*32768)),
		rand:    pnsSeed,
	}

	if c.pce != nil {
		d.setPCE(c.pce)
	} else {
		d.setSlots(defaultSlots[c.ChannelConfig], channels)
	}

	d.sbrOn = c.SBR || c.PS
	d.sbrDown = c.SBR && c.ExtSampleRate == c.SampleRate
	if d.sbrOn && d.coreCh == 1 {
		d.psOn = true
		d.setSlots(d.slots, d.coreCh)
	}

	return d, nil
}

// Config returns the current stream configuration, updated as implicit SBR and PS are found.
func (d *Decoder) Config() Config { return d.cfg }

func (d *Decoder) setSlots(s []slot, channels int) {
	d.slots = s
	d.used = make([]bool, len(s))
	d.sbr = make([]*sbrState, len(s))
	d.coreCh = channels
	out := channels
	if d.psOn && channels == 1 {
		out = 2
	} else {
		d.psOn = false
	}
	if len(d.chans) != out {
		d.chans = make([]channel, out)
	}
	if len(d.done) != channels {
		d.done = make([]bool, channels)
	}
	d.cfg.Channels = out
}

func (d *Decoder) enablePS() {
	if d.psOn || d.coreCh != 1 {
		return
	}

	d.psOn = true
	d.chans = append(d.chans, channel{})
	d.cfg.Channels = 2
}

const (
	spFL = iota
	spFR
	spFC
	spLFE
	spBL
	spBR
	spFLC
	spFRC
	spBC
	spSL
	spSR
	spTC
	spTFL
	spTFC
	spTFR
	spTBL
	spTBC
	spTBR
)

func pcePositions(p *pce) []int {
	lists := [3][]pceElem{p.front, p.side, p.back}
	pos := [3][][]int{}
	for i, l := range lists {
		pos[i] = make([][]int, len(l))
		for _, e := range l {
			if e.height > 1 {
				return nil
			}
		}
	}

	taken := 0
	set := func(list, i int, sp ...int) bool {
		for _, s := range sp {
			if taken&(1<<s) != 0 {
				return false
			}
			taken |= 1 << s
		}
		pos[list][i] = sp

		return true
	}

	pick := func(list, height int) []int {
		var idx []int
		for i, e := range lists[list] {
			if e.height == height {
				idx = append(idx, i)
			}
		}

		return idx
	}

	pairs := func(list int, idx []int) int {
		n := 0
		for _, i := range idx {
			if lists[list][i].cpe {
				n++
			}
		}

		return n
	}

	ok := true

	front := pick(0, 0)
	frontPairs := [][2]int{{spFL, spFR}}
	if pairs(0, front) == 2 {
		frontPairs = [][2]int{{spFLC, spFRC}, {spFL, spFR}}
	}
	fp := 0
	for k, i := range front {
		switch e := lists[0][i]; {
		case !e.cpe && k == 0:
			ok = ok && set(0, i, spFC)
		case e.cpe && fp < len(frontPairs):
			ok = ok && set(0, i, frontPairs[fp][0], frontPairs[fp][1])
			fp++
		default:
			ok = false
		}
	}

	side := pick(1, 0)
	for _, i := range side {
		ok = ok && lists[1][i].cpe && set(1, i, spSL, spSR)
	}

	back := pick(2, 0)
	backPairs := [][2]int{{spBL, spBR}}
	if pairs(2, back) == 2 && len(side) == 0 {
		backPairs = [][2]int{{spSL, spSR}, {spBL, spBR}}
	}
	bp := 0
	for _, i := range back {
		if lists[2][i].cpe {
			ok = ok && bp < len(backPairs) && set(2, i, backPairs[bp][0], backPairs[bp][1])
			bp++
		} else {
			ok = ok && set(2, i, spBC)
		}
	}

	for _, i := range pick(0, 1) {
		if lists[0][i].cpe {
			ok = ok && set(0, i, spTFL, spTFR)
		} else {
			ok = ok && set(0, i, spTFC)
		}
	}
	for _, i := range pick(1, 1) {
		ok = ok && !lists[1][i].cpe && set(1, i, spTC)
	}
	for _, i := range pick(2, 1) {
		if lists[2][i].cpe {
			ok = ok && set(2, i, spTBL, spTBR)
		} else {
			ok = ok && set(2, i, spTBC)
		}
	}

	if !ok || len(p.lfe) > 1 {
		return nil
	}

	var flat []int
	for _, l := range pos {
		for _, sp := range l {
			flat = append(flat, sp...)
		}
	}
	if len(p.lfe) == 1 {
		if taken&(1<<spLFE) != 0 {
			return nil
		}
		flat = append(flat, spLFE)
	}

	order := make([]int, len(flat))
	for i, s := range flat {
		for _, t := range flat {
			if t < s {
				order[i]++
			}
		}
	}

	return order
}

func (d *Decoder) setPCE(p *pce) {
	var s []slot
	n := 0

	order := pcePositions(p)
	at := func(i int) int {
		if order == nil {
			return i
		}

		return order[i]
	}

	for _, l := range [][]pceElem{p.front, p.side, p.back} {
		for _, e := range l {
			if e.cpe {
				s = append(s, slot{kind: elemCPE, tag: e.tag, ch: [2]int{at(n), at(n + 1)}})
				n += 2
			} else {
				s = append(s, slot{kind: elemSCE, tag: e.tag, ch: [2]int{at(n)}})
				n++
			}
		}
	}

	for _, t := range p.lfe {
		s = append(s, slot{kind: elemLFE, tag: t, ch: [2]int{at(n)}})
		n++
	}

	d.setSlots(s, n)
}

func (d *Decoder) findSlot(kind, tag int) int {
	pce := d.cfg.ChannelConfig == 0
	for i, s := range d.slots {
		if d.used[i] || s.kind != kind || pce && s.tag != tag {
			continue
		}
		d.used[i] = true

		return i
	}

	return -1
}

// Reset clears the state carried between access units, as after a seek.
func (d *Decoder) Reset() {
	for i := range d.chans {
		clear(d.chans[i].overlap[:])
		d.chans[i].shape = 0
	}
	clear(d.sbr)
	clear(d.cceChan[:])
	d.rand = pnsSeed
}

// Decode decodes one access unit (a raw_data_block) and appends its samples to dst, interleaved.
func (d *Decoder) Decode(dst []float32, au []byte) ([]float32, error) {
	var br bitReader
	br.init(au)

	if err := d.decodeBlock(&br); err != nil {
		return dst, err
	}

	return d.output(dst), nil
}

// DecodeADTS decodes one ADTS frame and appends its samples to dst, interleaved.
func (d *Decoder) DecodeADTS(dst []float32, frame []byte) ([]float32, error) {
	h, err := ParseADTS(frame)
	if err != nil {
		return dst, err
	}

	if h.Config.ObjectType != d.cfg.ObjectType || rateIndex(h.Config.SampleRate) != d.sfIndex || h.Config.ChannelConfig != d.cfg.ChannelConfig {
		return dst, ErrInvalid
	}

	if len(frame) < h.FrameLength {
		return dst, ErrInvalid
	}

	var br bitReader
	br.init(frame[h.HeaderLength:h.FrameLength])

	for range h.Blocks {
		if err := d.decodeBlock(&br); err != nil {
			return dst, err
		}
		if h.CRC && h.Blocks > 1 {
			br.read(16)
		}

		dst = d.output(dst)
	}

	return dst, nil
}

func (d *Decoder) output(dst []float32) []float32 {
	nch := len(d.chans)
	frame := d.frame
	if d.sbrOn && !d.sbrDown {
		frame *= 2
	}

	n := len(dst)
	dst = slices.Grow(dst, frame*nch)[:n+frame*nch]
	out := dst[n:]

	src := func(c int) []float32 {
		if d.sbrOn {
			return d.chans[c].sbrOut[:frame]
		}

		return d.chans[c].out[:frame]
	}

	switch nch {
	case 1:
		copy(out, src(0))
	case 2:
		interleave2(out, src(0), src(1))
	default:
		for c := range nch {
			for i, v := range src(c) {
				out[i*nch+c] = v
			}
		}
	}

	return dst
}

func (d *Decoder) decodeBlock(br *bitReader) error {
	start := br.pos()
	clear(d.used)
	clear(d.done)
	d.ncce, d.cceSeen = 0, 0
	for _, s := range d.sbr {
		if s != nil {
			s.valid = false
		}
	}

	prev, prevSlot := -1, -1
	for {
		id := int(br.read(3))
		if br.overrun() {
			return ErrInvalid
		}

		switch id {
		case elemSCE, elemLFE:
			tag := int(br.read(4))
			i := d.findSlot(id, tag)
			if i < 0 {
				return ErrInvalid
			}
			if err := d.decodeSCE(br, d.slots[i].ch[0], id, tag); err != nil {
				return err
			}
			prevSlot = i

		case elemCPE:
			tag := int(br.read(4))
			i := d.findSlot(id, tag)
			if i < 0 {
				return ErrInvalid
			}
			if err := d.decodeCPE(br, d.slots[i].ch, tag); err != nil {
				return err
			}
			prevSlot = i

		case elemCCE:
			if err := d.decodeCCE(br); err != nil {
				return err
			}

		case elemDSE:
			br.read(4)
			align := br.bit()
			n := int(br.read(8))
			if n == 255 {
				n += int(br.read(8))
			}
			if align {
				br.align(start)
			}
			br.skipBits(8 * n)

		case elemPCE:
			p, err := readPCE(br, start)
			if err != nil {
				return err
			}
			if d.cfg.ChannelConfig == 0 && !p.equal(d.cfg.pce) {
				d.cfg.pce = p
				d.setPCE(p)
				clear(d.done)
			}

		case elemFIL:
			n := int(br.read(4))
			if n == 15 {
				n += int(br.read(8)) - 1
			}
			if n > 0 {
				end := br.pos() + 8*n
				if t := br.peek(4); (t == extSBR || t == extSBRCRC) && prev >= 0 && prev != elemCCE {
					br.read(4)
					if err := d.decodeSBR(br, prevSlot, prev, t == extSBRCRC, end); err != nil {
						return err
					}
				}
				br.skipBits(end - br.pos())
			}

		case elemEND:
			if br.overrun() {
				return ErrInvalid
			}
			br.align(start)

			for _, ok := range d.done {
				if !ok {
					return ErrInvalid
				}
			}

			for c := range d.coreCh {
				if err := d.finish(&d.chans[c]); err != nil {
					return err
				}
			}

			if d.sbrOn {
				return d.applySBR()
			}

			return nil
		}

		if br.overrun() {
			return ErrInvalid
		}

		prev = id
		if id == elemDSE || id == elemPCE || id == elemFIL {
			prev = -1
		}
	}
}

func (d *Decoder) decodeSCE(br *bitReader, c, kind, tag int) error {
	s := &d.ics[0]
	ch := &d.chans[c]
	if err := d.readICS(br, s, false, ch.spec[:]); err != nil {
		return err
	}

	if hasIntensity(s) {
		return ErrInvalid
	}

	d.noise(s, ch.spec[:], nil, nil)
	keep(s, ch, kind, tag, 0)
	d.done[c] = true

	return nil
}

func (d *Decoder) decodeCPE(br *bitReader, cs [2]int, tag int) error {
	l, r := &d.ics[0], &d.ics[1]

	common := br.bit()
	msPresent := 0
	if common {
		if err := d.readICSInfo(br, &l.info); err != nil {
			return err
		}

		msPresent = int(br.read(2))
		switch msPresent {
		case 1:
			for g := range l.info.numGroups {
				for b := range l.info.maxSFB {
					d.msUsed[g][b] = br.bit()
				}
			}
		case 2:
			for g := range l.info.numGroups {
				for b := range l.info.maxSFB {
					d.msUsed[g][b] = true
				}
			}
		case 3:
			return ErrInvalid
		}

		r.info = l.info
	}

	cl, cr := &d.chans[cs[0]], &d.chans[cs[1]]
	if err := d.readICS(br, l, common, cl.spec[:]); err != nil {
		return err
	}
	if err := d.readICS(br, r, common, cr.spec[:]); err != nil {
		return err
	}
	if hasIntensity(l) {
		return ErrInvalid
	}

	if msPresent == 0 {
		d.noise(l, cl.spec[:], nil, nil)
		d.noise(r, cr.spec[:], nil, nil)
	} else {
		d.noise(l, cl.spec[:], nil, nil)
		d.noise(r, cr.spec[:], l, cl.spec[:])
		d.midSide(l, r, cl.spec[:], cr.spec[:])
	}

	d.intensity(r, msPresent, cl.spec[:], cr.spec[:])

	keep(l, cl, elemCPE, tag, 0)
	keep(r, cr, elemCPE, tag, 1)
	d.done[cs[0]] = true
	d.done[cs[1]] = true

	return nil
}

func keep(s *ics, ch *channel, kind, tag, side int) {
	ch.info = s.info
	ch.tnsPresent = s.tnsPresent
	if s.tnsPresent {
		ch.tns = s.tns
	}
	ch.kind, ch.tag, ch.side = kind, tag, side
}

func (d *Decoder) finish(ch *channel) error {
	if err := d.couple(ch, 0); err != nil {
		return err
	}

	if ch.tnsPresent {
		d.applyTNS(&ch.info, &ch.tns, ch.spec[:])
	}

	if err := d.couple(ch, 1); err != nil {
		return err
	}

	d.filterbank(&ch.info, ch)

	return d.couple(ch, 2)
}

func (d *Decoder) sbrState(slot int) *sbrState {
	if d.sbr[slot] == nil {
		d.sbr[slot] = newSBRState(2*d.cfg.SampleRate, d.frame)
		d.sbr[slot].down = d.sbrDown
	}

	return d.sbr[slot]
}

func (d *Decoder) decodeSBR(br *bitReader, slot, kind int, crc bool, end int) error {
	if kind == elemLFE || !d.sbrOn && d.cfg.noSBR {
		return nil
	}

	if !d.sbrOn {
		d.sbrOn = true
		d.cfg.SBR = true
		d.cfg.ExtSampleRate = 2 * d.cfg.SampleRate
		d.enablePS()
	}

	s := d.sbrState(slot)
	s.gotHeader = false
	err := s.parse(br, kind, crc, end)
	if s.gotHeader {
		d.sbrHeaders++
	}
	if err != nil {
		s.valid = false
		return err
	}

	if s.psBits > 0 && kind == elemSCE && d.coreCh == 1 {
		d.cfg.PS = true
	}

	return nil
}

func (d *Decoder) applySBR() error {
	for i, sl := range d.slots {
		s := d.sbrState(i)
		n := 1
		if sl.kind == elemCPE {
			n = 2
		}

		if s.valid {
			if s.nch != n {
				s.valid = false
			} else if err := s.decodeEnvelopes(); err != nil {
				return err
			}
		}

		frame := 2 * d.frame
		if d.sbrDown {
			frame = d.frame
		}

		for c := range n {
			ch := &d.chans[sl.ch[c]]
			var right []float32
			if d.psOn && sl.kind == elemSCE {
				if s.ps == nil {
					s.ps = newPSState()
				}
				right = d.chans[1].sbrOut[:frame]
			}
			s.process(c, ch.out[:d.frame], ch.sbrOut[:frame], right)
		}

		s.reset = false
	}

	return nil
}

func interleave2Go(dst, a, b []float32) {
	n := len(a)
	dst, b = dst[:2*n], b[:n]
	for i, v := range a {
		dst[2*i], dst[2*i+1] = v, b[i]
	}
}
