package aac

import "math"

const (
	onlyLong = iota
	longStart
	eightShort
	longStop
)

type tnsFilter struct {
	length    int
	order     int
	direction bool
	lpc       [32]float32
}

type tnsData struct {
	nFilt [8]int
	filt  [8][3]tnsFilter
}

type icsInfo struct {
	seq        int
	shape      int
	maxSFB     int
	numWindows int
	numGroups  int
	groupLen   [8]int
	swb        []uint16
	numSWB     int
	winLen     int
}

type ics struct {
	info       icsInfo
	globalGain int
	cb         [8][64]uint8
	sf         [8][64]int16
	tnsPresent bool
	tns        tnsData
	q          [1024]int32
}

func (d *Decoder) readICSInfo(br *bitReader, info *icsInfo) error {
	br.read(1)
	info.seq = int(br.read(2))
	info.shape = int(br.read(1))

	if info.seq == eightShort {
		info.maxSFB = int(br.read(4))
		grouping := br.read(7)
		info.numWindows = 8
		info.numGroups = 1
		info.groupLen = [8]int{1}
		for i := 6; i >= 0; i-- {
			if grouping>>uint(i)&1 != 0 {
				info.groupLen[info.numGroups-1]++
			} else {
				info.groupLen[info.numGroups] = 1
				info.numGroups++
			}
		}
		info.swb = d.set.swbShort[d.sfIndex]
		info.winLen = d.frame / 8
	} else {
		info.maxSFB = int(br.read(6))
		info.numWindows = 1
		info.numGroups = 1
		info.groupLen = [8]int{1}
		if br.bit() {
			return ErrInvalid
		}
		info.swb = d.set.swbLong[d.sfIndex]
		info.winLen = d.frame
	}

	info.numSWB = len(info.swb) - 1
	if info.maxSFB > info.numSWB {
		return ErrInvalid
	}

	return nil
}

func (d *Decoder) readICS(br *bitReader, s *ics, commonWindow bool, spec []float32) error {
	s.globalGain = int(br.read(8))

	if !commonWindow {
		if err := d.readICSInfo(br, &s.info); err != nil {
			return err
		}
	}

	info := &s.info

	if err := readSections(br, s); err != nil {
		return err
	}

	if err := readScalefactors(br, s); err != nil {
		return err
	}

	var pulses [4][2]int
	numPulse := 0
	if br.bit() {
		if info.seq == eightShort {
			return ErrInvalid
		}

		numPulse = int(br.read(2)) + 1
		start := int(br.read(6))
		if start >= info.numSWB {
			return ErrInvalid
		}

		k := int(info.swb[start])
		for i := range numPulse {
			k += int(br.read(5))
			pulses[i] = [2]int{k, int(br.read(4))}
		}

		if k >= int(info.swb[info.numSWB]) {
			return ErrInvalid
		}
	}

	s.tnsPresent = br.bit()
	if s.tnsPresent {
		if err := readTNS(br, s); err != nil {
			return err
		}
	}

	if br.bit() {
		return ErrInvalid
	}

	if err := readSpectrum(br, s, spec); err != nil {
		return err
	}

	for i := range numPulse {
		k, amp := pulses[i][0], int32(pulses[i][1])
		if s.q[k] > 0 {
			s.q[k] += amp
		} else {
			s.q[k] -= amp
		}

		b := 0
		for int(info.swb[b+1]) <= k {
			b++
		}
		if cb := s.cb[0][b]; b >= info.maxSFB || cb == zeroHCB || cb >= noiseHCB {
			continue
		}
		j := s.q[k] + iqOff
		if uint32(j) >= uint32(len(invQuant)) {
			return ErrInvalid
		}
		spec[k] = invQuant[j] * pow2SF[s.sf[0][b]]
	}

	return nil
}

func readSections(br *bitReader, s *ics) error {
	info := &s.info

	bits, esc := uint(5), uint32(31)
	if info.seq == eightShort {
		bits, esc = 3, 7
	}

	for g := range info.numGroups {
		k := 0
		for k < info.maxSFB {
			cb := uint8(br.read(4))
			if cb == 12 {
				return ErrInvalid
			}

			n := 0
			for {
				incr := br.read(bits)
				n += int(incr)
				if incr != esc {
					break
				}
				if br.overrun() {
					return ErrInvalid
				}
			}

			if k+n > info.maxSFB {
				return ErrInvalid
			}

			for i := k; i < k+n; i++ {
				s.cb[g][i] = cb
			}
			k += n

			if n == 0 && br.overrun() {
				return ErrInvalid
			}
		}
	}

	return nil
}

func readScalefactors(br *bitReader, s *ics) error {
	info := &s.info
	t := &huffTables[0]

	sf := s.globalGain
	isPos := 0
	noise := s.globalGain - 90
	first := true

	for g := range info.numGroups {
		for b := range info.maxSFB {
			switch s.cb[g][b] {
			case zeroHCB:
				s.sf[g][b] = 0

			case intensityHCB, intensityHCB2:
				v, ok := br.huff(t)
				if !ok {
					return ErrInvalid
				}
				isPos += v - 60
				if isPos < -255 || isPos > 255 {
					return ErrInvalid
				}
				s.sf[g][b] = int16(isPos)

			case noiseHCB:
				if first {
					noise += int(br.read(9)) - 256
					first = false
				} else {
					v, ok := br.huff(t)
					if !ok {
						return ErrInvalid
					}
					noise += v - 60
				}
				if noise < -255 || noise > 255 {
					return ErrInvalid
				}
				s.sf[g][b] = int16(noise)

			default:
				v, ok := br.huff(t)
				if !ok {
					return ErrInvalid
				}
				sf += v - 60
				if sf < 0 || sf > 255 {
					return ErrInvalid
				}
				s.sf[g][b] = int16(sf)
			}
		}
	}

	return nil
}

func readTNS(br *bitReader, s *ics) error {
	info := &s.info

	nBits, lBits, oBits, maxOrder := uint(2), uint(6), uint(5), 12
	if info.seq == eightShort {
		nBits, lBits, oBits, maxOrder = 1, 4, 3, 7
	}

	for w := range info.numWindows {
		n := int(br.read(nBits))
		s.tns.nFilt[w] = n
		if n == 0 {
			continue
		}

		res := int(br.read(1))
		for f := range n {
			flt := &s.tns.filt[w][f]
			flt.length = int(br.read(lBits))
			flt.order = int(br.read(oBits))
			if flt.order == 0 {
				continue
			}
			if flt.order > maxOrder {
				return ErrInvalid
			}

			flt.direction = br.bit()
			compress := int(br.read(1))
			bits := uint(3 + res - compress)

			iq := (float64(int(1)<<(res+2)) - 0.5) / (math.Pi / 2)
			iqm := (float64(int(1)<<(res+2)) + 0.5) / (math.Pi / 2)

			var coef [32]float64
			for i := range flt.order {
				v := int(br.read(bits))
				if v >= 1<<(bits-1) {
					v -= 1 << bits
				}
				if v >= 0 {
					coef[i] = math.Sin(float64(v) / iq)
				} else {
					coef[i] = math.Sin(float64(v) / iqm)
				}
			}

			var a, tmp [32]float64
			for m := 1; m <= flt.order; m++ {
				for i := 1; i < m; i++ {
					tmp[i] = a[i] + coef[m-1]*a[m-i]
				}
				for i := 1; i < m; i++ {
					a[i] = tmp[i]
				}
				a[m] = coef[m-1]
			}

			for i := 1; i <= flt.order; i++ {
				flt.lpc[i] = float32(a[i])
			}
		}
	}

	return nil
}

func specSign(v, signs int32, sh uint32) int32 {
	m := -(signs >> (sh & 3) & 1)

	return v ^ m - m
}

func readSpectrum(br *bitReader, s *ics, spec []float32) error {
	info := &s.info
	clear(spec[:1024])

	win := 0
	for g := range info.numGroups {
		for b := range info.maxSFB {
			cb := int(s.cb[g][b])
			if cb == zeroHCB || cb >= noiseHCB {
				continue
			}

			t := &specTables[cb]
			gain := pow2SF[s.sf[g][b]]
			dim := 2
			if cb <= 4 {
				dim = 4
			}

			lo, hi := int(info.swb[b]), int(info.swb[b+1])
			for w := range info.groupLen[g] {
				q := s.q[(win+w)*info.winLen:][:hi]
				x := spec[(win+w)*info.winLen:][:hi]
				if dim == 4 {
					for k := lo; k+4 <= hi; k += 4 {
						e, signs := br.specSigns(t)
						if e&0x1f == 0 {
							return ErrInvalid
						}
						sh := e >> 9
						d := (*[4]int32)(q[k : k+4])
						d[0] = specSign(int32(e<<12)>>29, signs, sh)
						d[1] = specSign(int32(e<<9)>>29, signs, sh>>2)
						d[2] = specSign(int32(e<<6)>>29, signs, sh>>4)
						d[3] = specSign(int32(e<<3)>>29, signs, sh>>6)
						o := (*[4]float32)(x[k : k+4])
						o[0] = invQuant[d[0]+iqOff] * gain
						o[1] = invQuant[d[1]+iqOff] * gain
						o[2] = invQuant[d[2]+iqOff] * gain
						o[3] = invQuant[d[3]+iqOff] * gain
					}

					continue
				}

				for k := lo; k+2 <= hi; k += 2 {
					e, signs := br.specSigns(t)
					if e&0x1f == 0 {
						return ErrInvalid
					}
					sh := e >> 9
					d := (*[2]int32)(q[k : k+2])
					d[0] = specSign(int32(e<<9)>>26, signs, sh)
					d[1] = specSign(int32(e<<3)>>26, signs, sh>>2)

					if cb == escHCB {
						for j := range 2 {
							v := q[k+j]
							if v != 16 && v != -16 {
								continue
							}

							n := uint(4)
							for br.bit() {
								n++
								if n > 12 {
									return ErrInvalid
								}
							}

							e := int32(1)<<n + int32(br.read(n))
							if v < 0 {
								e = -e
							}
							q[k+j] = e
						}
					}
					x[k] = invQuant[d[0]+iqOff] * gain
					x[k+1] = invQuant[d[1]+iqOff] * gain
				}
			}
		}
		win += info.groupLen[g]
	}

	if br.overrun() {
		return ErrInvalid
	}

	return nil
}
