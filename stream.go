package aac

import (
	"errors"
	"io"
)

const (
	adtsLookahead = 8191 + 7
	syncWindow    = 32 << 10
	headerProbe   = 128
)

var errBackward = errors.New("aac: backward read on an unseekable stream")

type source struct {
	r  io.Reader
	s  io.ReadSeeker
	at int64
}

func (s *source) read(p []byte, off int64, atLeast int) (int, error) {
	if s.at != off {
		switch {
		case s.s != nil:
			if _, err := s.s.Seek(off, io.SeekStart); err != nil {
				return 0, err
			}
		case off > s.at:
			n, err := io.CopyN(io.Discard, s.r, off-s.at)
			s.at += n
			if err != nil {
				return 0, err
			}
		default:
			return 0, errBackward
		}
		s.at = off
	}
	n, err := io.ReadAtLeast(s.r, p, atLeast)
	s.at += int64(n)
	if err == io.ErrUnexpectedEOF {
		err = io.EOF
	}

	return n, err
}

func adtsSync(b []byte) bool { return len(b) >= 4 && b[0] == 0xff && b[1]&0xf6 == 0xf0 }

func adtsCompatible(lock, b []byte) bool {
	return adtsSync(b) && b[1]&0x08 == lock[1]&0x08 && b[2]&0xfd == lock[2]&0xfd && b[3]&0xc0 == lock[3]&0xc0
}

func id3v2Size(b []byte) int {
	if len(b) < 10 || string(b[:3]) != "ID3" || b[3] == 0xff || b[4] == 0xff || (b[6]|b[7]|b[8]|b[9])&0x80 != 0 {
		return 0
	}
	n := 10 + (int(b[6])<<21 | int(b[7])<<14 | int(b[8])<<7 | int(b[9]))
	if b[5]&0x10 != 0 {
		n += 10
	}

	return n
}

func tagAt(b []byte) bool {
	for _, m := range []string{"TAG", "ID3", "APETAGEX"} {
		if len(b) >= len(m) && string(b[:len(m)]) == m {
			return true
		}
	}

	return false
}

type framer struct {
	src    *source
	data   []byte
	pos    int
	off    int64
	eof    bool
	lock   [4]byte
	locked bool
	known  bool
}

func (f *framer) reset(off int64) {
	f.data, f.pos, f.off, f.eof = f.data[:0], 0, off, false
}

func (f *framer) fill(need int) error {
	for len(f.data)-f.pos < need && !f.eof {
		if f.pos > 0 {
			n := copy(f.data, f.data[f.pos:])
			f.data, f.off, f.pos = f.data[:n], f.off+int64(f.pos), 0
		}
		if cap(f.data) < need {
			d := make([]byte, len(f.data), max(need, 2*cap(f.data)))
			copy(d, f.data)
			f.data = d
		}
		l := len(f.data)
		n, err := f.src.read(f.data[l:cap(f.data)], f.off+int64(l), need-l)
		f.data = f.data[:l+n]
		switch {
		case err == io.EOF:
			f.eof = true
		case err != nil:
			return err
		}
	}

	return nil
}

func (f *framer) skip(n int) {
	if b := len(f.data) - f.pos; n > b {
		f.off += int64(f.pos + n)
		f.data, f.pos = f.data[:0], 0
		return
	}
	f.pos += n
}

func (f *framer) frameAt(b, lock []byte) int {
	h, err := ParseADTS(b)
	if err != nil || h.FrameLength > len(b) {
		return 0
	}
	rest := b[h.FrameLength:]
	if len(rest) < 7 && !f.eof || len(rest) >= 7 && !adtsCompatible(lock, rest) && !tagAt(rest) {
		return 0
	}

	return h.FrameLength
}

func (f *framer) next() (int64, []byte, error) {
	for {
		if err := f.fill(adtsLookahead); err != nil {
			return 0, nil, err
		}
		b := f.data[f.pos:]
		if len(b) < 7 {
			f.skip(len(b))
			return 0, nil, io.EOF
		}
		if f.locked && adtsCompatible(f.lock[:], b) {
			if h, err := ParseADTS(b); err == nil && h.FrameLength <= len(b) {
				return f.take(h.FrameLength)
			}
		}
		f.locked = false
		if err := f.fill(syncWindow); err != nil {
			return 0, nil, err
		}
		b = f.data[f.pos:]
		if n := id3v2Size(b); n > 0 {
			f.skip(n)
			continue
		}
		found := false
		for i := 0; i+7 <= len(b); i++ {
			if !adtsSync(b[i:]) || f.known && !adtsCompatible(f.lock[:], b[i:]) {
				continue
			}
			if n := f.frameAt(b[i:], b[i:i+4]); n > 0 {
				copy(f.lock[:], b[i:i+4])
				f.locked, f.known, found = true, true, true
				f.skip(i)
				break
			}
		}
		if found {
			continue
		}
		if f.eof {
			f.skip(len(b))
			return 0, nil, io.EOF
		}
		f.skip(max(1, len(b)-adtsLookahead))
	}
}

func (f *framer) take(n int) (int64, []byte, error) {
	off := f.off + int64(f.pos)
	b := f.data[f.pos : f.pos+n]
	f.pos += n

	return off, b, nil
}

type frameAt struct {
	off    int64
	at     int64
	blocks int
}

// Reader decodes an ADTS stream to interleaved float32 samples.
type Reader struct {
	src   source
	fr    framer
	scan  *framer
	dec   *Decoder
	probe *Decoder
	base  Config
	cfg   Config
	spf   int64
	ch    int64
	index []frameAt
	frame int64
	at    int64
	total int64
	out   int64
	buf   []float32
	tmp   []float32
	ptmp  []float32
	pcm   []float32
	err   error
}

// NewReader returns a Reader that decodes from r, seekable when r is an io.ReadSeeker.
func NewReader(r io.Reader) (*Reader, error) {
	m := &Reader{src: source{r: r}, total: -1}
	var base int64
	if s, ok := r.(io.ReadSeeker); ok {
		if cur, err := s.Seek(0, io.SeekCurrent); err == nil {
			m.src.s, m.src.at, base = s, cur, cur
		}
	}
	m.fr = framer{src: &m.src, off: base}

	off, frame, err := m.fr.next()
	if err == io.EOF {
		return nil, ErrInvalid
	}
	if err != nil {
		return nil, err
	}
	h, err := ParseADTS(frame)
	if err != nil {
		return nil, err
	}
	m.base = h.Config
	if m.dec, err = NewDecoder(h.Config); err != nil {
		return nil, err
	}
	m.tmp, err = m.dec.DecodeADTS(m.tmp[:0], frame)
	m.cfg = m.dec.Config()
	m.ch = int64(m.cfg.Channels)
	if m.ch <= 0 {
		return nil, ErrInvalid
	}
	m.spf = int64(h.Config.FrameLength)
	if m.cfg.SBR && m.cfg.ExtSampleRate > m.cfg.SampleRate {
		m.spf *= 2
	}
	if n := int64(len(m.tmp)); err == nil && m.ch > 0 && n > 0 {
		m.spf = n / m.ch / int64(h.Blocks)
	}
	m.emit(h.Blocks, err)
	m.index = append(m.index, frameAt{off: off, blocks: h.Blocks})
	m.frame, m.at = 1, int64(h.Blocks)*m.spf

	return m, nil
}

// Config returns the stream configuration; with SBR the output rate is ExtSampleRate.
func (m *Reader) Config() Config { return m.cfg }

// Length returns the stream length in samples per channel, or -1 while it is unknown.
func (m *Reader) Length() int64 {
	if m.total < 0 && m.src.s != nil {
		_ = m.scanTo(-1)
	}

	return m.total
}

func (m *Reader) emit(blocks int, err error) {
	n := int(int64(blocks) * m.spf * m.ch)
	if cap(m.buf) < n {
		m.buf = make([]float32, n)
	}
	m.buf = m.buf[:n]
	if err != nil || len(m.tmp) != n {
		clear(m.buf)
	}
	if err == nil {
		copy(m.buf, m.tmp)
	}
	m.pcm = m.buf
}

func (m *Reader) note(k, off int64, blocks int) {
	if k == int64(len(m.index)) {
		m.index = append(m.index, frameAt{off: off, at: m.at, blocks: blocks})
	}
}

func (m *Reader) end() int64 {
	last := m.index[len(m.index)-1]

	return last.at + int64(last.blocks)*m.spf
}

func (m *Reader) scanTo(k int64) error {
	for k < 0 || int64(len(m.index)) <= k {
		if m.scan == nil {
			last := m.index[len(m.index)-1]
			s := &framer{src: &m.src, lock: m.fr.lock, locked: true, known: true, off: last.off}
			if _, _, err := s.next(); err != nil {
				return err
			}
			m.scan = s
		}
		off, f, err := m.scan.next()
		if err == io.EOF {
			m.total = m.end()
			return nil
		}
		if err != nil {
			return err
		}
		h, _ := ParseADTS(f)
		m.index = append(m.index, frameAt{off: off, at: m.end(), blocks: h.Blocks})
	}

	return nil
}

func (m *Reader) decodeNext() error {
	if m.total >= 0 && m.at >= m.total {
		return io.EOF
	}
	off, frame, err := m.fr.next()
	if err == io.EOF && m.total < 0 {
		m.total = m.at
	}
	if err != nil {
		return err
	}
	h, _ := ParseADTS(frame)
	m.note(m.frame, off, h.Blocks)
	m.tmp, err = m.dec.DecodeADTS(m.tmp[:0], frame)
	m.emit(h.Blocks, err)
	m.frame++
	m.at += int64(h.Blocks) * m.spf

	return nil
}

// Read decodes interleaved samples into p, silence for frames that fail, and returns io.EOF at the end.
func (m *Reader) Read(p []float32) (int, error) {
	n := 0
	for n < len(p) {
		if len(m.pcm) == 0 {
			if m.err != nil {
				break
			}
			m.err = m.decodeNext()
			continue
		}
		c := copy(p[n:], m.pcm)
		m.pcm = m.pcm[c:]
		n += c
	}
	m.out += int64(n)
	if n > 0 {
		return n, nil
	}

	return 0, m.err
}

func (m *Reader) headerFrame(k int64) int64 {
	if m.probe == nil {
		if d, err := NewDecoder(m.base); err == nil {
			m.probe = d
		}
	}
	if m.probe == nil {
		return k
	}
	p := &framer{src: &m.src, lock: m.fr.lock, locked: true, known: true}
	for j := k; j >= max(0, k-headerProbe); j-- {
		p.reset(m.index[j].off)
		_, f, err := p.next()
		if err != nil {
			return k
		}
		m.probe.Reset()
		n := m.probe.sbrHeaders
		m.ptmp, _ = m.probe.DecodeADTS(m.ptmp[:0], f)
		if m.probe.sbrHeaders > n {
			return j
		}
	}

	return k
}

// Seek sets the position in samples per channel for the next Read, as io.Seeker does in bytes.
func (m *Reader) Seek(offset int64, whence int) (int64, error) {
	pos := m.out / m.ch
	if m.src.s == nil {
		return pos, ErrUnsupported
	}
	t := offset
	switch whence {
	case io.SeekCurrent:
		t += pos
	case io.SeekEnd:
		if err := m.scanTo(-1); err != nil {
			return pos, err
		}
		t += m.total
	case io.SeekStart:
	default:
		return pos, ErrInvalid
	}
	if t < 0 {
		return pos, ErrInvalid
	}
	for m.total < 0 && m.end() <= t {
		if err := m.scanTo(int64(len(m.index))); err != nil {
			return pos, err
		}
	}
	if m.total >= 0 && t >= m.total {
		m.pcm, m.out, m.err = m.buf[:0], m.total*m.ch, io.EOF
		m.frame, m.at = int64(len(m.index)), m.total
		return m.total, nil
	}
	k := int64(len(m.index)) - 1
	for k > 0 && m.index[k].at > t {
		k--
	}
	s := max(0, k-1)
	if m.cfg.SBR {
		s = max(0, min(s, m.headerFrame(max(0, k-1))-1))
	}
	m.dec.Reset()
	m.fr.reset(m.index[s].off)
	m.fr.locked = true
	m.frame, m.at, m.err = s, m.index[s].at, nil
	for m.frame <= k {
		if m.err = m.decodeNext(); m.err != nil {
			m.pcm, m.out = m.buf[:0], t*m.ch
			if m.err != io.EOF {
				return t, m.err
			}
			return t, nil
		}
	}
	m.pcm, m.out = m.pcm[min((t-m.index[k].at)*m.ch, int64(len(m.pcm))):], t*m.ch

	return t, nil
}
