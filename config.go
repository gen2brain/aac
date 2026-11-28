package aac

import "slices"

const (
	aotLC  = 2
	aotSBR = 5
	aotPS  = 29
)

// Config is a decoded AudioSpecificConfig.
type Config struct {
	// ObjectType is the audio object type of the core coder, 2 for AAC-LC.
	ObjectType int
	// SampleRate is the sampling rate of the core coder.
	SampleRate int
	// Channels is the number of channels; Decoder.Config reports 2 for mono HE-AAC.
	Channels int
	// ChannelConfig is the channel configuration, 0 when a program config element gives the layout.
	ChannelConfig int
	// FrameLength is the number of core samples per channel and frame, 1024 or 960.
	FrameLength int
	// SBR reports spectral band replication (HE-AAC).
	SBR bool
	// PS reports parametric stereo (HE-AAC v2).
	PS bool
	// ExtSampleRate is the output sampling rate with SBR.
	ExtSampleRate int

	pce   *pce
	noSBR bool
}

type pceElem struct {
	cpe    bool
	tag    int
	height int
}

type pce struct {
	front []pceElem
	side  []pceElem
	back  []pceElem
	lfe   []int
}

func (p *pce) equal(o *pce) bool {
	return o != nil && slices.Equal(p.front, o.front) && slices.Equal(p.side, o.side) && slices.Equal(p.back, o.back) && slices.Equal(p.lfe, o.lfe)
}

func (p *pce) channels() int {
	n := len(p.lfe)
	for _, l := range [][]pceElem{p.front, p.side, p.back} {
		for _, e := range l {
			n++
			if e.cpe {
				n++
			}
		}
	}

	return n
}

var configChannels = [16]int{0, 1, 2, 3, 4, 5, 6, 8, 0, 0, 0, 7, 8, 0, 8, 0}

func readPCE(br *bitReader, start int) (*pce, error) {
	p := &pce{}

	br.read(4)
	br.read(2)
	br.read(4)

	nFront := int(br.read(4))
	nSide := int(br.read(4))
	nBack := int(br.read(4))
	nLFE := int(br.read(2))
	nAssoc := int(br.read(3))
	nCC := int(br.read(4))

	if br.bit() {
		br.read(4)
	}
	if br.bit() {
		br.read(4)
	}
	if br.bit() {
		br.read(3)
	}

	elems := func(n int) []pceElem {
		l := make([]pceElem, n)
		for i := range l {
			l[i].cpe = br.bit()
			l[i].tag = int(br.read(4))
		}

		return l
	}

	p.front = elems(nFront)
	p.side = elems(nSide)
	p.back = elems(nBack)

	p.lfe = make([]int, nLFE)
	for i := range p.lfe {
		p.lfe[i] = int(br.read(4))
	}

	br.skipBits(4*nAssoc + 5*nCC)
	br.align(start)

	n := int(br.read(8))
	from := br.pos()
	if n > 0 && br.peek(8) == 0xac {
		br.read(8)
		for _, l := range [][]pceElem{p.front, p.side, p.back} {
			for i := range l {
				l[i].height = int(br.read(2))
			}
		}
		br.align(start)
		br.read(8)
	}
	if used := br.pos() - from; used <= 8*n {
		br.skipBits(8*n - used)
	} else {
		return nil, ErrInvalid
	}

	if br.overrun() {
		return nil, ErrInvalid
	}

	return p, nil
}

func readAOT(br *bitReader) int {
	aot := int(br.read(5))
	if aot == 31 {
		aot = 32 + int(br.read(6))
	}

	return aot
}

func readRate(br *bitReader) (int, int, error) {
	idx := int(br.read(4))
	if idx == 15 {
		rate := int(br.read(24))
		if rate == 0 {
			return 0, 0, ErrInvalid
		}

		return rate, rateIndex(rate), nil
	}

	if idx >= len(sampleRates) {
		return 0, 0, ErrInvalid
	}

	return sampleRates[idx], idx, nil
}

// ParseConfig parses an AudioSpecificConfig, the decoder configuration of MP4 and Matroska.
func ParseConfig(asc []byte) (Config, error) {
	var br bitReader
	br.init(asc)

	var c Config
	var err error

	c.ObjectType = readAOT(&br)
	if c.SampleRate, _, err = readRate(&br); err != nil {
		return c, err
	}
	c.ChannelConfig = int(br.read(4))

	ext := 0
	if c.ObjectType == aotSBR || c.ObjectType == aotPS {
		ext = aotSBR
		c.SBR = true
		c.PS = c.ObjectType == aotPS
		if c.ExtSampleRate, _, err = readRate(&br); err != nil {
			return c, err
		}
		c.ObjectType = readAOT(&br)
	}

	switch c.ObjectType {
	case 1, 2, 3, 4, 6, 7, 17, 19, 20, 21, 22, 23:
		c.FrameLength = 1024
		if br.bit() {
			c.FrameLength = 960
		}
		if br.bit() {
			br.read(14)
		}
		extFlag := br.bit()

		if c.ChannelConfig == 0 {
			if c.pce, err = readPCE(&br, 0); err != nil {
				return c, err
			}
		}

		if c.ObjectType == 6 || c.ObjectType == 20 {
			br.read(3)
		}

		if extFlag {
			if c.ObjectType == 22 {
				br.read(16)
			}
			if c.ObjectType == 17 || c.ObjectType == 19 || c.ObjectType == 20 || c.ObjectType == 23 {
				br.read(3)
			}
			br.read(1)
		}

	default:
		return c, ErrUnsupported
	}

	if ext != aotSBR && br.left() >= 16 {
		if br.read(11) == 0x2b7 {
			if readAOT(&br) == aotSBR {
				c.SBR = br.bit()
				c.noSBR = !c.SBR
				if c.SBR {
					if c.ExtSampleRate, _, err = readRate(&br); err != nil {
						return c, err
					}
					if br.left() >= 12 && br.read(11) == 0x548 {
						c.PS = br.bit()
					}
				}
			}
		}
	}

	if br.overrun() {
		return c, ErrInvalid
	}

	if c.pce != nil {
		c.Channels = c.pce.channels()
	} else {
		c.Channels = configChannels[c.ChannelConfig]
	}

	if c.ChannelConfig != 0 && c.Channels == 0 {
		return c, ErrUnsupported
	}

	return c, nil
}

// ADTSHeader is the header of an ADTS frame.
type ADTSHeader struct {
	// Config is the stream configuration the header describes.
	Config Config
	// FrameLength is the frame size in bytes, header included.
	FrameLength int
	// HeaderLength is the header size in bytes.
	HeaderLength int
	// Blocks is the number of raw data blocks in the frame.
	Blocks int
	// CRC reports a frame protected by CRC.
	CRC bool
}

// ParseADTS parses the ADTS header at the start of b.
func ParseADTS(b []byte) (ADTSHeader, error) {
	var h ADTSHeader
	if len(b) < 7 {
		return h, ErrInvalid
	}

	var br bitReader
	br.init(b)

	if br.read(12) != 0xfff {
		return h, ErrInvalid
	}
	br.read(3)
	h.CRC = !br.bit()

	c := &h.Config
	c.ObjectType = int(br.read(2)) + 1
	sf := int(br.read(4))
	if sf >= len(sampleRates) {
		return h, ErrInvalid
	}
	c.SampleRate = sampleRates[sf]
	br.read(1)
	c.ChannelConfig = int(br.read(3))
	c.Channels = configChannels[c.ChannelConfig]
	c.FrameLength = 1024
	br.read(4)
	h.FrameLength = int(br.read(13))
	br.read(11)
	h.Blocks = int(br.read(2)) + 1

	h.HeaderLength = 7
	if h.CRC {
		h.HeaderLength += 2 * h.Blocks
	}

	if h.FrameLength < h.HeaderLength {
		return h, ErrInvalid
	}

	return h, nil
}
