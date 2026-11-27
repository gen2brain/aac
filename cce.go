package aac

import "math"

type cceTarget struct {
	cpe  bool
	tag  int
	l, r bool
}

type cce struct {
	indSw   bool
	domain  int
	targets []cceTarget
	info    icsInfo
	cb      [8][64]uint8
	gains   [17][8][64]float32
	spec    [1024]float32
	time    []float32
}

var cceScale = [4]float64{1.0905077326652577, 1.189207115002721, math.Sqrt2, 2}

func (d *Decoder) decodeCCE(br *bitReader) error {
	tag := int(br.read(4))

	if d.ncce == len(d.cces) {
		d.cces = append(d.cces, &cce{})
	}
	c := d.cces[d.ncce]
	d.ncce++

	c.indSw = br.bit()
	n := int(br.read(3)) + 1
	lists := 0
	c.targets = c.targets[:0]
	for range n {
		lists++
		t := cceTarget{cpe: br.bit(), tag: int(br.read(4))}
		if t.cpe {
			t.l, t.r = br.bit(), br.bit()
			if t.l && t.r {
				lists++
			}
		}
		c.targets = append(c.targets, t)
	}

	c.domain = int(br.read(1))
	sign := br.bit()
	scale := cceScale[br.read(2)]

	s := &d.ics[0]
	if err := d.readICS(br, s, false); err != nil {
		return err
	}

	if err := d.dequant(s, c.spec[:]); err != nil {
		return err
	}

	info := &s.info
	for g := range info.numGroups {
		for b := range info.maxSFB {
			if s.cb[g][b] == intensityHCB || s.cb[g][b] == intensityHCB2 {
				return ErrInvalid
			}
		}
	}

	d.noise(s, c.spec[:], nil, nil)
	if s.tnsPresent {
		d.applyTNS(info, &s.tns, c.spec[:])
	}

	c.info = s.info
	c.cb = s.cb

	t := &huffTables[0]
	for g := range info.numGroups {
		for b := range info.maxSFB {
			c.gains[0][g][b] = 1
		}
	}

	for li := 1; li < lists; li++ {
		common := true
		if !c.indSw {
			common = br.bit()
		}

		if common {
			v, ok := br.huff(t)
			if !ok {
				return ErrInvalid
			}
			gain := float32(math.Pow(scale, -float64(v-60)))
			for g := range 8 {
				for b := range 64 {
					c.gains[li][g][b] = gain
				}
			}

			continue
		}

		acc := 0
		for g := range info.numGroups {
			for b := range info.maxSFB {
				if s.cb[g][b] == zeroHCB {
					continue
				}

				v, ok := br.huff(t)
				if !ok {
					return ErrInvalid
				}
				v -= 60

				acc += v
				e, neg := acc, false
				if sign {
					e, neg = acc>>1, acc&1 != 0
				}

				gain := float32(math.Pow(scale, -float64(e)))
				if neg {
					gain = -gain
				}
				c.gains[li][g][b] = gain
			}
		}
	}

	if br.overrun() {
		return ErrInvalid
	}

	if c.indSw {
		ch := d.cceChan[tag]
		if ch == nil {
			ch = &channel{}
			d.cceChan[tag] = ch
		}
		ch.spec = c.spec
		d.filterbank(&c.info, ch)
		c.time = ch.out[:d.frame]
	}

	return nil
}

func (d *Decoder) couple(ch *channel, stage int) error {
	for _, c := range d.cces[:d.ncce] {
		li := 0
		for _, t := range c.targets {
			if !t.cpe {
				if ch.kind == elemSCE && ch.tag == t.tag {
					if err := d.coupleOne(ch, c, li, stage); err != nil {
						return err
					}
				}
				li++

				continue
			}

			addressed := ch.kind == elemCPE && ch.tag == t.tag
			if !t.l && !t.r {
				if addressed {
					if err := d.coupleOne(ch, c, li, stage); err != nil {
						return err
					}
				}
				li++
			}
			if t.l {
				if addressed && ch.side == 0 {
					if err := d.coupleOne(ch, c, li, stage); err != nil {
						return err
					}
				}
				li++
			}
			if t.r {
				if addressed && ch.side == 1 {
					if err := d.coupleOne(ch, c, li, stage); err != nil {
						return err
					}
				}
				li++
			}
		}
	}

	return nil
}

func (d *Decoder) coupleOne(ch *channel, c *cce, li, stage int) error {
	if c.indSw {
		if stage == 2 {
			gain := c.gains[li][0][0]
			for i, v := range c.time {
				ch.out[i] += gain * v
			}
		}

		return nil
	}

	if stage != c.domain {
		return nil
	}

	info := &c.info
	if info.seq != ch.info.seq || info.numGroups != ch.info.numGroups || info.groupLen != ch.info.groupLen {
		return ErrInvalid
	}

	win := 0
	for g := range info.numGroups {
		for b := range info.maxSFB {
			if c.cb[g][b] == zeroHCB {
				continue
			}

			gain := c.gains[li][g][b]
			lo, hi := int(info.swb[b]), int(info.swb[b+1])
			for w := range info.groupLen[g] {
				off := (win + w) * info.winLen
				src, dst := c.spec[off+lo:off+hi], ch.spec[off+lo:off+hi]
				for i, v := range src {
					dst[i] += gain * v
				}
			}
		}
		win += info.groupLen[g]
	}

	return nil
}
