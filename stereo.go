package aac

import "math"

func (d *Decoder) dequant(s *ics, spec []float32) error {
	info := &s.info
	clear(spec[:1024])

	win := 0
	for g := range info.numGroups {
		for b := range info.maxSFB {
			cb := s.cb[g][b]
			if cb == zeroHCB || cb >= noiseHCB {
				continue
			}

			gain := pow2SF[s.sf[g][b]]
			lo, hi := int(info.swb[b]), int(info.swb[b+1])
			for w := range info.groupLen[g] {
				off := (win + w) * info.winLen
				q, x := s.q[off+lo:off+hi], spec[off+lo:off+hi]
				x = x[:len(q)]
				for i, v := range q {
					j := v + iqOff
					if uint32(j) >= uint32(len(invQuant)) {
						return ErrInvalid
					}
					x[i] = invQuant[j] * gain
				}
			}
		}
		win += info.groupLen[g]
	}

	return nil
}

func (d *Decoder) noise(s *ics, spec []float32, left *ics, lspec []float32) {
	info := &s.info

	win := 0
	for g := range info.numGroups {
		for b := range info.maxSFB {
			if s.cb[g][b] != noiseHCB {
				continue
			}

			gain := exp2Quarter(int(s.sf[g][b]))
			lo, hi := int(info.swb[b]), int(info.swb[b+1])

			if left != nil && d.msUsed[g][b] && left.cb[g][b] == noiseHCB {
				ratio := exp2Quarter(int(s.sf[g][b] - left.sf[g][b]))
				for w := range info.groupLen[g] {
					off := (win + w) * info.winLen
					for i := off + lo; i < off+hi; i++ {
						spec[i] = lspec[i] * ratio
					}
				}

				continue
			}

			for w := range info.groupLen[g] {
				off := (win + w) * info.winLen
				x := spec[off+lo : off+hi]

				var energy float32
				for i := range x {
					d.rand = d.rand*1664525 + 1013904223
					v := float32(int32(d.rand))
					x[i] = v
					energy += v * v
				}

				scale := gain / float32(math.Sqrt(float64(energy)))
				for i := range x {
					x[i] *= scale
				}
			}
		}
		win += info.groupLen[g]
	}
}

func (d *Decoder) midSide(l, r *ics, ls, rs []float32) {
	info := &l.info

	win := 0
	for g := range info.numGroups {
		for b := range info.maxSFB {
			if !d.msUsed[g][b] || l.cb[g][b] >= noiseHCB || r.cb[g][b] >= noiseHCB {
				continue
			}

			lo, hi := int(info.swb[b]), int(info.swb[b+1])
			for w := range info.groupLen[g] {
				off := (win + w) * info.winLen
				x, y := ls[off+lo:off+hi], rs[off+lo:off+hi]
				for i := range x {
					m, s := x[i], y[i]
					x[i], y[i] = m+s, m-s
				}
			}
		}
		win += info.groupLen[g]
	}
}

func (d *Decoder) intensity(r *ics, msPresent int, ls, rs []float32) {
	info := &r.info

	win := 0
	for g := range info.numGroups {
		for b := range info.maxSFB {
			cb := r.cb[g][b]
			if cb != intensityHCB && cb != intensityHCB2 {
				continue
			}

			scale := exp2Quarter(-int(r.sf[g][b]))
			if cb == intensityHCB2 {
				scale = -scale
			}
			if msPresent == 1 && d.msUsed[g][b] {
				scale = -scale
			}

			lo, hi := int(info.swb[b]), int(info.swb[b+1])
			for w := range info.groupLen[g] {
				off := (win + w) * info.winLen
				x, y := ls[off+lo:off+hi], rs[off+lo:off+hi]
				for i := range x {
					y[i] = x[i] * scale
				}
			}
		}
		win += info.groupLen[g]
	}
}

func (d *Decoder) applyTNS(info *icsInfo, tns *tnsData, spec []float32) {

	maxBands := tnsMaxBandsLong[d.sfIndex]
	if info.seq == eightShort {
		maxBands = tnsMaxBandsShort[d.sfIndex]
	}
	limit := min(maxBands, info.maxSFB)
	size := info.winLen

	for w := range info.numWindows {
		bottom := info.numSWB
		for f := range tns.nFilt[w] {
			flt := &tns.filt[w][f]
			top := bottom
			bottom = max(top-flt.length, 0)
			if flt.order == 0 {
				continue
			}

			start := int(info.swb[min(bottom, limit)])
			end := int(info.swb[min(top, limit)])
			if start >= end {
				continue
			}

			x := spec[w*size : (w+1)*size]
			lpc := flt.lpc[1 : flt.order+1]

			var state [32]float32
			if flt.direction {
				for i := end - 1; i >= start; i-- {
					v := x[i]
					for j, a := range lpc {
						v -= a * state[j]
					}
					copy(state[1:len(lpc)], state[:len(lpc)-1])
					state[0] = v
					x[i] = v
				}
			} else {
				for i := start; i < end; i++ {
					v := x[i]
					for j, a := range lpc {
						v -= a * state[j]
					}
					copy(state[1:len(lpc)], state[:len(lpc)-1])
					state[0] = v
					x[i] = v
				}
			}
		}
	}
}

func (d *Decoder) filterbank(info *icsInfo, ch *channel) {
	n, sw := d.frame, d.frame/8
	h := n / 2
	fs := d.set
	out, ov := ch.out[:n], ch.overlap[:n]
	prev, cur := ch.shape, info.shape
	zero := fs.zero[:n]

	if info.seq == eightShort {
		mid, hs := (n-sw)/2, sw/2
		buf := d.buf[:2*n]
		clear(buf)
		u := d.tmp[:sw]
		srR := fs.shortR[cur][:sw]
		for w := range 8 {
			d.short.dct4(u, ch.spec[w*sw:])

			left := fs.short[cur][:sw]
			if w == 0 {
				left = fs.short[prev][:sw]
			}

			o := buf[mid+sw*w : mid+sw*w+2*sw]
			winAdd(o[:hs], o[:hs], u[hs:], left[:hs])
			winSubRev(o[hs:sw], o[hs:sw], u[hs:], left[hs:])
			winSubRev(o[sw:sw+hs], o[sw:sw+hs], u[:hs], srR[:hs])
			winSub(o[sw+hs:], o[sw+hs:], u[:hs], srR[hs:])
		}

		winAdd(out, ov, buf[:n], fs.ones[:n])
		copy(ov, buf[n:])
		ch.shape = cur

		return
	}

	u := d.buf[:n]
	d.long.dct4(u, ch.spec[:])

	wl, wr := fs.long[prev][:n], fs.longR[cur][:n]
	switch info.seq {
	case longStart:
		wr = fs.startR[cur][:n]
	case longStop:
		wl = fs.stop[prev][:n]
	}

	winAdd(out[:h], ov[:h], u[h:], wl[:h])
	winSubRev(out[h:], ov[h:], u[h:], wl[h:])
	winSubRev(ov[:h], zero[:h], u[:h], wr[:h])
	winSub(ov[h:], zero[h:], u[:h], wr[h:])
	ch.shape = cur
}

func winAddGo(d, a, s, w []float32) {
	n := len(d)
	a, s, w = a[:n], s[:n], w[:n]
	for i := range d {
		d[i] = a[i] + s[i]*w[i]
	}
}

func winSubGo(d, a, s, w []float32) {
	n := len(d)
	a, s, w = a[:n], s[:n], w[:n]
	for i := range d {
		d[i] = a[i] - s[i]*w[i]
	}
}

func winSubRevGo(d, a, s, w []float32) {
	n := len(d)
	a, s, w = a[:n], s[:n], w[:n]
	for i := range d {
		d[i] = a[i] - s[n-1-i]*w[i]
	}
}
