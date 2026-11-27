package aac

import (
	"math"
	"sync"
)

const sbrCols = sbrMaxSlots + sbrHFGen

type sbrChannel struct {
	anaX [320]float32
	synV [1280]float32

	xLow  [sbrCols][32]complex64
	xHigh [sbrCols][64]complex64
	y     [sbrCols][64]complex64
	yPrev [sbrCols][64]complex64

	tELastPrev int
	kxPrev     int
	mPrev      int

	prevEnv     [sbrMaxBands]int
	prevEnvHigh bool
	prevNoise   [sbrMaxNoise]int
	prevInvf    [sbrMaxNoise]int
	prevBw      [sbrMaxNoise]float32
	havePrev    bool

	sIndexPrev [sbrMaxBands]bool
	envKxPrev  int
	laPrev     int
	lePrev     int
	gTail      [4][sbrMaxBands]float32
	qTail      [4][sbrMaxBands]float32
	haveTail   bool
	indexNoise int
	indexSine  int
	started    bool

	eOrig [sbrMaxEnv][sbrMaxBands]float32
	qOrig [2][sbrMaxNoise]float32
	eAbs  [sbrMaxEnv][sbrMaxBands]int
	qAbs  [2][sbrMaxNoise]int
}

type sbrState struct {
	fs        int
	slots     int
	header    sbrHeader
	hasHeader bool
	tables    *sbrTables
	reset     bool

	valid    bool
	coupling bool
	nch      int
	frames   [2]sbrFrame
	ch       [2]*sbrChannel

	psData []byte
	psBits int
	down   bool

	ps  *psState
	xs  [sbrMaxSlots + psLookahead][64]complex64
	psL [sbrMaxSlots][64]complex64
	psR [sbrMaxSlots][64]complex64
	psV [1280]float32
}

type qmfBank struct {
	fft  *fft
	pre  []complex64
	post []complex64
	re   []float32
	im   []float32
}

func newQMFBank(n int, pre, post func(int) complex128, npre, npost int) *qmfBank {
	q := &qmfBank{fft: newFFT(n), pre: make([]complex64, npre), post: make([]complex64, npost), re: make([]float32, n), im: make([]float32, n)}
	for i := range q.pre {
		q.pre[i] = complex64(pre(i))
	}
	for i := range q.post {
		q.post[i] = complex64(post(i))
	}

	return q
}

func cis(x float64) complex128 {
	s, c := math.Sincos(x)

	return complex(c, s)
}

var (
	qmfOnce sync.Once
	qmfAna  *qmfBank
	qmfSyn  *qmfBank
	qmfDown *qmfBank
)

func initQMF() {
	qmfOnce.Do(func() {
		qmfAna = newQMFBank(64,
			func(n int) complex128 { return cis(math.Pi * float64(n) / 64) },
			func(k int) complex128 { return 2 * cis(-math.Pi*(float64(k)+0.5)/128) },
			64, 32)
		qmfSyn = newQMFBank(128,
			func(k int) complex128 { return cis(-255*math.Pi*(float64(k)+0.5)/128) / 64 },
			func(n int) complex128 { return cis(math.Pi * float64(n) / 128) },
			64, 128)
		qmfDown = newQMFBank(64,
			func(k int) complex128 { return cis(-127.5*math.Pi*(float64(k)+0.5)/64) / 64 },
			func(n int) complex128 { return cis(math.Pi * float64(n) / 64) },
			32, 64)
	})
}

func (q *qmfBank) analyze(u *[64]float32, out *[32]complex64) {
	re, im, rev := q.re, q.im, q.fft.rev
	for n, v := range u {
		j := rev[n]
		re[j], im[j] = real(q.pre[n])*v, imag(q.pre[n])*v
	}

	q.fft.inverse(re, im)

	for k := range out {
		out[k] = q.post[k] * complex(re[k], im[k])
	}
}

func (q *qmfBank) synthesize(x []complex64, v []float32) {
	re, im, rev := q.re, q.im, q.fft.rev
	clear(re)
	clear(im)
	for k, c := range x {
		y := c * q.pre[k]
		j := rev[k]
		re[j], im[j] = real(y), imag(y)
	}

	q.fft.inverse(re, im)

	for n := range v {
		p := q.post[n]
		v[n] = real(p)*re[n] - imag(p)*im[n]
	}
}

func newSBRState(fs, frame int) *sbrState {
	initSBRHuff()
	initQMF()

	s := &sbrState{fs: fs, slots: 16}
	if frame == 960 {
		s.slots = 15
	}

	return s
}

func (s *sbrState) channel(c int) *sbrChannel {
	if s.ch[c] == nil {
		s.ch[c] = &sbrChannel{tELastPrev: s.slots}
	}

	return s.ch[c]
}

func (s *sbrState) parse(br *bitReader, kind int, crc bool, end int) error {
	s.valid = false

	if crc {
		br.read(10)
	}

	if br.bit() {
		h := readSBRHeader(br)
		if !s.hasHeader || h.geometry(&s.header) || s.tables == nil {
			t, err := newSBRTables(s.fs, &h)
			if err != nil {
				return err
			}
			s.tables = t
			s.reset = true
		} else if h.limiterBands != s.header.limiterBands {
			s.tables.buildLimiter(h.limiterBands)
		}
		s.header, s.hasHeader = h, true
	}

	if !s.hasHeader {
		return nil
	}

	t := s.tables
	amp := s.header.ampRes
	s.psBits = 0

	switch kind {
	case elemSCE:
		s.nch, s.coupling = 1, false
		if br.bit() {
			br.read(4)
		}
		f := &s.frames[0]
		if err := readSBRGrid(br, &f.grid, amp); err != nil {
			return err
		}
		readSBRDtdf(br, f)
		readSBRInvf(br, f, t)
		if err := readSBREnvelope(br, f, t, false, false); err != nil {
			return err
		}
		if err := readSBRNoise(br, f, t, false, false); err != nil {
			return err
		}
		readSBRHarmonic(br, f, t)

	case elemCPE:
		s.nch = 2
		if br.bit() {
			br.read(8)
		}
		s.coupling = br.bit()
		f0, f1 := &s.frames[0], &s.frames[1]
		if s.coupling {
			if err := readSBRGrid(br, &f0.grid, amp); err != nil {
				return err
			}
			f1.grid = f0.grid
			readSBRDtdf(br, f0)
			readSBRDtdf(br, f1)
			readSBRInvf(br, f0, t)
			f1.invf = f0.invf
			if err := readSBREnvelope(br, f0, t, true, false); err != nil {
				return err
			}
			if err := readSBRNoise(br, f0, t, true, false); err != nil {
				return err
			}
			if err := readSBREnvelope(br, f1, t, true, true); err != nil {
				return err
			}
			if err := readSBRNoise(br, f1, t, true, true); err != nil {
				return err
			}
		} else {
			if err := readSBRGrid(br, &f0.grid, amp); err != nil {
				return err
			}
			if err := readSBRGrid(br, &f1.grid, amp); err != nil {
				return err
			}
			readSBRDtdf(br, f0)
			readSBRDtdf(br, f1)
			readSBRInvf(br, f0, t)
			readSBRInvf(br, f1, t)
			for i, f := range []*sbrFrame{f0, f1} {
				if err := readSBREnvelope(br, f, t, false, i == 1); err != nil {
					return err
				}
			}
			for i, f := range []*sbrFrame{f0, f1} {
				if err := readSBRNoise(br, f, t, false, i == 1); err != nil {
					return err
				}
			}
		}
		readSBRHarmonic(br, f0, t)
		readSBRHarmonic(br, f1, t)

	default:
		return ErrInvalid
	}

	if br.bit() {
		n := int(br.read(4))
		if n == 15 {
			n += int(br.read(8))
		}
		left := 8 * n
		for left > 7 {
			id := int(br.read(2))
			left -= 2
			if id == sbrExtPS && kind == elemSCE && s.psBits == 0 {
				s.psData = s.psData[:0]
				s.psBits = left
				for b := left; b > 0; b -= 8 {
					k := min(b, 8)
					s.psData = append(s.psData, byte(br.read(uint(k))<<(8-k)))
				}
				left = 0
			}
			if left > 0 {
				br.skipBits(left)
				left = 0
			}
		}
	}

	if br.overrun() || br.pos() > end {
		return ErrInvalid
	}

	for c := range s.nch {
		if err := s.frames[c].grid.times(s.slots); err != nil {
			return err
		}
	}

	s.valid = true

	return nil
}

func (s *sbrState) decodeEnvelopes() {
	t := s.tables

	for c := range s.nch {
		ch := s.channel(c)
		f := &s.frames[c]
		g := &f.grid

		if s.reset {
			ch.havePrev = false
		}

		delta := 1
		if s.coupling && c == 1 {
			delta = 2
		}

		for l := range g.numEnv {
			high := g.freqRes[l]
			n := t.nLow
			if high {
				n = t.nHigh
			}

			if !f.dfEnv[l] {
				acc := 0
				for k := range n {
					acc += f.env[l][k] * delta
					ch.eAbs[l][k] = acc
				}
				continue
			}

			var prev []int
			prevHigh := high
			if l > 0 {
				pn := t.nLow
				if g.freqRes[l-1] {
					pn = t.nHigh
				}
				prev, prevHigh = ch.eAbs[l-1][:pn], g.freqRes[l-1]
			} else if ch.havePrev {
				pn := t.nLow
				if ch.prevEnvHigh {
					pn = t.nHigh
				}
				prev, prevHigh = ch.prevEnv[:pn], ch.prevEnvHigh
			}

			for k := range n {
				ref := 0
				if prev != nil {
					idx := k
					switch {
					case high && !prevHigh:
						idx = t.hiToLo[k]
					case !high && prevHigh:
						idx = t.loToHi[k]
					}
					if idx < len(prev) {
						ref = prev[idx]
					}
				}
				ch.eAbs[l][k] = ref + f.env[l][k]*delta
			}
		}

		for l := range g.numNoise {
			if !f.dfNoise[l] {
				acc := 0
				for k := range t.nQ {
					acc += f.noise[l][k] * delta
					ch.qAbs[l][k] = acc
				}
				continue
			}

			for k := range t.nQ {
				ref := 0
				if l > 0 {
					ref = ch.qAbs[l-1][k]
				} else if ch.havePrev {
					ref = ch.prevNoise[k]
				}
				ch.qAbs[l][k] = ref + f.noise[l][k]*delta
			}
		}

		last := g.numEnv - 1
		copy(ch.prevEnv[:], ch.eAbs[last][:])
		ch.prevEnvHigh = g.freqRes[last]
		copy(ch.prevNoise[:], ch.qAbs[g.numNoise-1][:])
		ch.havePrev = true
	}

	if s.coupling {
		s.dequantCoupled()
		return
	}

	for c := range s.nch {
		ch := s.ch[c]
		g := &s.frames[c].grid
		a := 1.0
		if !g.ampRes {
			a = 2
		}
		for l := range g.numEnv {
			for k := range sbrMaxBands {
				ch.eOrig[l][k] = float32(64 * math.Exp2(float64(ch.eAbs[l][k])/a))
			}
		}
		for l := range g.numNoise {
			for k := range t.nQ {
				ch.qOrig[l][k] = float32(math.Exp2(6 - float64(ch.qAbs[l][k])))
			}
		}
	}
}

func (s *sbrState) dequantCoupled() {
	l0, l1 := s.ch[0], s.ch[1]
	g := &s.frames[0].grid
	a, pan := 1.0, 12.0
	if !g.ampRes {
		a, pan = 2, 24
	}

	for l := range g.numEnv {
		for k := range sbrMaxBands {
			avg := 64 * math.Exp2(float64(l0.eAbs[l][k])/a+1)
			ratio := math.Exp2((pan - float64(l1.eAbs[l][k])) / a)
			l0.eOrig[l][k] = float32(avg / (1 + ratio))
			l1.eOrig[l][k] = float32(avg / (1 + 1/ratio))
		}
	}

	for l := range g.numNoise {
		for k := range s.tables.nQ {
			avg := math.Exp2(6 - float64(l0.qAbs[l][k]) + 1)
			ratio := math.Exp2(12 - float64(l1.qAbs[l][k]))
			l0.qOrig[l][k] = float32(avg / (1 + ratio))
			l1.qOrig[l][k] = float32(avg / (1 + 1/ratio))
		}
	}
}

func (ch *sbrChannel) analyze(in []float32, slots int) {
	copy(ch.xLow[:sbrHFGen], ch.xLow[2*slots:2*slots+sbrHFGen])

	var u [64]float32
	x := &ch.anaX
	for sl := range 2 * slots {
		copy(x[32:], x[:288])
		for n := range 32 {
			x[31-n] = in[sl*32+n] * 32768
		}

		for n := range 64 {
			var acc float32
			for j := range 5 {
				i := n + 64*j
				acc += x[i] * qmfWindow[2*i]
			}
			u[n] = acc
		}

		qmfAna.analyze(&u, &ch.xLow[sbrHFGen+sl])
	}
}

func (s *sbrState) synth(v *[1280]float32, x *[64]complex64, out []float32, l int) {
	if s.down {
		synthesizeDown(v, x, out[l*32:])
	} else {
		synthesize(v, x, out[l*64:])
	}
}

func synthesizeDown(v *[1280]float32, x *[64]complex64, out []float32) {
	w := v[:640]
	copy(w[64:], w[:576])
	qmfDown.synthesize(x[:32], w[:64])

	for k := range 32 {
		var acc float32
		for n := range 5 {
			acc += w[128*n+k]*qmfWindow[2*(64*n+k)] + w[128*n+96+k]*qmfWindow[2*(64*n+32+k)]
		}
		out[k] = acc / 32768
	}
}

func synthesize(v *[1280]float32, x *[64]complex64, out []float32) {
	copy(v[128:], v[:1152])
	qmfSyn.synthesize(x[:], v[:128])

	for k := range 64 {
		var acc float32
		for n := range 5 {
			acc += v[256*n+k]*qmfWindow[128*n+k] + v[256*n+192+k]*qmfWindow[128*n+64+k]
		}
		out[k] = acc / 32768
	}
}

var sbrNewBw = [4][4]float32{
	{0, 0.6, 0.9, 0.98},
	{0.6, 0.75, 0.9, 0.98},
	{0, 0.75, 0.9, 0.98},
	{0, 0.75, 0.9, 0.98},
}

func (s *sbrState) hfGenerate(ch *sbrChannel, f *sbrFrame) {
	t := s.tables
	lf := 2 * s.slots

	var bw [sbrMaxNoise]float32
	for i := range t.nQ {
		prevMode, prevBw := 0, float32(0)
		if !s.reset {
			prevMode, prevBw = ch.prevInvf[i], ch.prevBw[i]
		}
		nb := sbrNewBw[prevMode][f.invf[i]]
		var v float32
		if nb < prevBw {
			v = 0.75*nb + 0.25*prevBw
		} else {
			v = 0.90625*nb + 0.09375*prevBw
		}
		if v < 0.015625 {
			v = 0
		}
		bw[i] = v
	}
	ch.prevInvf, ch.prevBw = f.invf, bw

	for c := range ch.xHigh {
		clear(ch.xHigh[c][:])
	}

	var alpha [32][2]complex64
	var have [32]bool

	g := &f.grid
	lo, hi := 2*g.tE[0], 2*g.tE[g.numEnv]

	k := t.kx
	for pi, pn := range t.pNum {
		for x := range pn {
			p := t.pStart[pi] + x
			if !have[p] {
				alpha[p] = predict(&ch.xLow, p, lf)
				have[p] = true
			}

			b := bw[t.bandQ[k-t.kx]]
			a0 := alpha[p][0] * complex(b, 0)
			a1 := alpha[p][1] * complex(b*b, 0)
			for l := lo; l < hi; l++ {
				c := l + sbrHFAdj
				ch.xHigh[c][k] = ch.xLow[c][p] + a0*ch.xLow[c-1][p] + a1*ch.xLow[c-2][p]
			}
			k++
		}
	}
}

func predict(xl *[sbrCols][32]complex64, k, lf int) [2]complex64 {
	var p01, p02, p11, p12, p22 complex128
	for n := range lf + 6 {
		x0 := complex128(xl[n+sbrHFAdj][k])
		x1 := complex128(xl[n+sbrHFAdj-1][k])
		x2 := complex128(xl[n+sbrHFAdj-2][k])
		p01 += x0 * conj(x1)
		p02 += x0 * conj(x2)
		p11 += x1 * conj(x1)
		p12 += x1 * conj(x2)
		p22 += x2 * conj(x2)
	}

	var a0, a1 complex128
	d := real(p22)*real(p11) - (real(p12)*real(p12)+imag(p12)*imag(p12))/(1+1e-6)
	if d != 0 {
		a1 = (p01*p12 - p02*complex(real(p11), 0)) / complex(d, 0)
	}
	if real(p11) != 0 {
		a0 = -(p01 + a1*conj(p12)) / complex(real(p11), 0)
	}

	if abs2(a0) >= 16 || abs2(a1) >= 16 {
		return [2]complex64{}
	}

	return [2]complex64{complex64(a0), complex64(a1)}
}

func conj(c complex128) complex128 { return complex(real(c), -imag(c)) }

func abs2(c complex128) float64 { return real(c)*real(c) + imag(c)*imag(c) }

var sbrLimGain = [4]float32{0.70795, 1, 1.41254, 1e10}

var sbrHSmooth = [5]float32{0.33333333333333, 0.30150283239582, 0.21816949906249, 0.11516383427084, 0.03183050093751}

var sbrPhi = [4]complex64{1, 1i, -1, -1i}

func (s *sbrState) adjust(ch *sbrChannel, f *sbrFrame) {
	t := s.tables
	g := &f.grid
	h := &s.header
	m, kx := t.m, t.kx
	le := g.numEnv

	if s.reset || !ch.started {
		ch.indexNoise, ch.indexSine = 0, 0
		clear(ch.sIndexPrev[:])
		ch.haveTail = false
		ch.laPrev, ch.lePrev = -1, 0
		ch.started = true
	}

	laPrev := -1
	if ch.laPrev == ch.lePrev {
		laPrev = 0
	}

	var sIndex, sMap [sbrMaxEnv][sbrMaxBands]bool
	var eCurr, eMap, qMap [sbrMaxEnv][sbrMaxBands]float32

	for l := range le {
		bands, f0 := t.bandLo[:], t.low
		if g.freqRes[l] {
			bands, f0 = t.bandHi[:], t.high
		}

		kq := 0
		if g.numNoise == 2 && g.tE[l] >= g.tQ[1] {
			kq = 1
		}

		for i := range m {
			eMap[l][i] = ch.eOrig[l][bands[i]]
			qMap[l][i] = ch.qOrig[kq][t.bandQ[i]]
		}

		if f.harmonic {
			for i := range t.nHigh {
				if !f.addHarmonic[i] {
					continue
				}
				mid := (t.high[i+1] + t.high[i]) / 2
				rel := mid - kx
				if rel < 0 || rel >= m {
					continue
				}
				prevRel := mid - ch.envKxPrev
				prevOn := prevRel >= 0 && prevRel < sbrMaxBands && ch.sIndexPrev[prevRel]
				if l >= g.lA || prevOn {
					sIndex[l][rel] = true
				}
			}
		}

		for b := range len(f0) - 1 {
			lo, hi := f0[b]-kx, f0[b+1]-kx
			any := false
			for j := lo; j < hi; j++ {
				any = any || sIndex[l][j]
			}
			if any {
				for j := lo; j < hi; j++ {
					sMap[l][j] = true
				}
			}
		}

		lo, hi := 2*g.tE[l]+sbrHFAdj, 2*g.tE[l+1]+sbrHFAdj
		width := float32(hi - lo)
		if h.interpolFreq {
			for i := range m {
				var sum float32
				for c := lo; c < hi; c++ {
					v := ch.xHigh[c][kx+i]
					sum += real(v)*real(v) + imag(v)*imag(v)
				}
				eCurr[l][i] = sum / width
			}
		} else {
			for b := range len(f0) - 1 {
				var sum float32
				for j := f0[b]; j < f0[b+1]; j++ {
					for c := lo; c < hi; c++ {
						v := ch.xHigh[c][j]
						sum += real(v)*real(v) + imag(v)*imag(v)
					}
				}
				avg := sum / (width * float32(f0[b+1]-f0[b]))
				for j := f0[b]; j < f0[b+1]; j++ {
					eCurr[l][j-kx] = avg
				}
			}
		}
	}

	limGain := sbrLimGain[h.limiterGains]
	var gBoost, qBoost, sBoost [sbrMaxEnv][sbrMaxBands]float32

	for l := range le {
		dl := float32(1)
		if l == g.lA || l == laPrev {
			dl = 0
		}

		var qm, sm, gn, gMax, qLim, gLim [sbrMaxBands]float32
		for i := range m {
			eo, q := eMap[l][i], qMap[l][i]
			qm[i] = sqrt32(eo * q / (1 + q))
			if sIndex[l][i] {
				sm[i] = sqrt32(eo / (1 + q))
			}
			if sMap[l][i] {
				gn[i] = sqrt32(eo / (1 + eCurr[l][i]) * (q / (1 + q)))
			} else {
				gn[i] = sqrt32(eo / ((1 + eCurr[l][i]) * (1 + dl*q)))
			}
		}

		for b := range len(t.lim) - 1 {
			lo, hi := max(t.lim[b]-kx, 0), min(max(t.lim[b+1]-kx, 0), m)
			num, den := float32(1e-12), float32(1e-12)
			for i := lo; i < hi; i++ {
				num += eMap[l][i]
				den += eCurr[l][i]
			}
			gm := min(sqrt32(num/den)*limGain, 1e5)
			for i := lo; i < hi; i++ {
				gMax[i] = gm
			}
		}

		for i := range m {
			qLim[i] = qm[i]
			if gn[i] > 0 {
				qLim[i] = min(qm[i], qm[i]*gMax[i]/gn[i])
			}
			gLim[i] = min(gn[i], gMax[i])
		}

		for b := range len(t.lim) - 1 {
			lo, hi := max(t.lim[b]-kx, 0), min(max(t.lim[b+1]-kx, 0), m)
			num, den := float32(1e-12), float32(1e-12)
			for i := lo; i < hi; i++ {
				num += eMap[l][i]
				ds := float32(1)
				if sm[i] != 0 || l == g.lA || l == laPrev {
					ds = 0
				}
				den += eCurr[l][i]*gLim[i]*gLim[i] + sm[i]*sm[i] + ds*qLim[i]*qLim[i]
			}
			boost := min(sqrt32(num/den), 1.584893192)
			for i := lo; i < hi; i++ {
				gBoost[l][i] = gLim[i] * boost
				qBoost[l][i] = qLim[i] * boost
				sBoost[l][i] = sm[i] * boost
			}
		}
	}

	hsl := 4
	if h.smoothingMode {
		hsl = 0
	}

	i0, iEnd := 2*g.tE[0], 2*g.tE[le]
	n := iEnd - i0

	var gTemp, qTemp [sbrCols + 4][sbrMaxBands]float32
	for j := range hsl {
		if ch.haveTail {
			gTemp[j], qTemp[j] = ch.gTail[j], ch.qTail[j]
		} else {
			gTemp[j], qTemp[j] = gBoost[0], qBoost[0]
		}
	}

	env := func(i int) int {
		for e := range le {
			if i >= 2*g.tE[e] && i < 2*g.tE[e+1] {
				return e
			}
		}

		return le - 1
	}

	for c := range n {
		l := env(i0 + c)
		gTemp[c+hsl], qTemp[c+hsl] = gBoost[l], qBoost[l]
	}

	for c := range ch.y {
		clear(ch.y[c][:])
	}

	fNoise, fSine := ch.indexNoise, ch.indexSine
	for c := range n {
		i := i0 + c
		l := env(i)
		col := i + sbrHFAdj
		smooth := l != g.lA && l != laPrev && hsl != 0
		fSine = (ch.indexSine + c) % 4
		phi := sbrPhi[fSine]

		for j := range m {
			k := kx + j

			gf := gTemp[c+hsl][j]
			if smooth {
				gf = 0
				for q := 0; q <= hsl; q++ {
					gf += gTemp[c+hsl-q][j] * sbrHSmooth[q]
				}
			}

			var qf float32
			switch {
			case l == g.lA || l == laPrev || sBoost[l][j] != 0:
			case hsl != 0:
				for q := 0; q <= hsl; q++ {
					qf += qTemp[c+hsl-q][j] * sbrHSmooth[q]
				}
			default:
				qf = qTemp[c+hsl][j]
			}

			fNoise = (ch.indexNoise + c*m + j + 1) % 512
			out := ch.xHigh[col][k]*complex(gf, 0) + sbrNoise[fNoise]*complex(qf, 0)

			if sIndex[l][j] {
				sv := sBoost[l][j]
				alt := float32(1)
				if k%2 == 1 {
					alt = -1
				}
				out += complex(sv*real(phi), sv*alt*imag(phi))
			}

			ch.y[col][k] = out
		}
	}

	if n > 0 {
		ch.indexNoise = fNoise
		ch.indexSine = (fSine + 1) % 4
	}

	if hsl > 0 {
		for j := range hsl {
			ch.gTail[j], ch.qTail[j] = gTemp[n+j], qTemp[n+j]
		}
		ch.haveTail = true
	}

	ch.sIndexPrev = sIndex[le-1]
	ch.envKxPrev = kx
	ch.laPrev = g.lA
	ch.lePrev = le
}

func sqrt32(x float32) float32 { return float32(math.Sqrt(float64(x))) }

func (s *sbrState) process(c int, in, out, right []float32) {
	ch := s.channel(c)
	lf := 2 * s.slots

	ch.analyze(in, s.slots)

	kx := 32
	if s.valid && s.tables != nil {
		kx = s.tables.kx
	}
	for c := sbrHFGen; c < sbrHFGen+lf; c++ {
		clear(ch.xLow[c][kx:])
	}

	xs := &s.xs
	top := 0
	if !s.valid || s.tables == nil {
		for l := range lf {
			xs[l] = [64]complex64{}
			copy(xs[l][:32], ch.xLow[l+sbrHFAdj][:])
		}
		for c := range ch.yPrev {
			clear(ch.yPrev[c][:])
		}
		ch.tELastPrev = s.slots
	} else {
		t := s.tables
		f := &s.frames[c]

		s.hfGenerate(ch, f)
		s.adjust(ch, f)

		lTemp := max(2*ch.tELastPrev-lf, 0)
		for l := range lf {
			x := &xs[l]
			*x = [64]complex64{}
			kxc, mc := t.kx, t.m
			y := &ch.y[l+sbrHFAdj]
			if l < lTemp {
				kxc, mc = ch.kxPrev, ch.mPrev
				y = &ch.yPrev[l+sbrHFAdj+lf]
			}
			copy(x[:min(kxc, 32)], ch.xLow[l+sbrHFAdj][:min(kxc, 32)])
			copy(x[kxc:min(kxc+mc, 64)], y[kxc:min(kxc+mc, 64)])
		}

		ch.yPrev = ch.y
		ch.tELastPrev = f.grid.tE[f.grid.numEnv]
		ch.kxPrev, ch.mPrev = t.kx, t.m
		top = t.kx + t.m
	}

	if s.ps != nil && right != nil {
		for l := lf; l < lf+psLookahead; l++ {
			xs[l] = [64]complex64{}
			copy(xs[l][:5], ch.xLow[l+sbrHFAdj][:5])
		}

		present := s.valid && s.psBits > 0
		if present {
			ok, err := s.ps.parse(s.psData, s.psBits)
			present = ok && err == nil
		}

		if s.ps.process(xs, lf, present, top, s.psL[:lf], s.psR[:lf]) {
			for l := range lf {
				s.synth(&ch.synV, &s.psL[l], out, l)
				s.synth(&s.psV, &s.psR[l], right, l)
			}

			return
		}
	}

	for l := range lf {
		s.synth(&ch.synV, &xs[l], out, l)
	}
	if right != nil {
		copy(right, out[:len(right)])
	}
}
