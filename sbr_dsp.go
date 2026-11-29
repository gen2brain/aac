package aac

import (
	"math"
)

const sbrCols = sbrMaxSlots + sbrHFGen

type sbrChannel struct {
	anaX qmfRing
	synV qmfRing
	u    [64]float32

	xLow  [sbrCols][32]complex64
	xHigh [sbrCols][64]complex64
	ys    [2][sbrCols][64]complex64
	yi    int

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
	gotHeader bool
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

	gPtr   [sbrCols + 4]*[sbrMaxBands]float32
	qPtr   [sbrCols + 4]*[sbrMaxBands]float32
	gRow   [sbrMaxBands]float32
	qRow   [sbrMaxBands]float32
	gBoost [sbrMaxEnv][sbrMaxBands]float32
	qBoost [sbrMaxEnv][sbrMaxBands]float32
	qEff   [sbrMaxEnv][sbrMaxBands]float32
	zero   [sbrMaxBands]float32
	a0     [sbrMaxBands]complex64
	a1     [sbrMaxBands]complex64
	cov    [8][32]float64

	ps  *psState
	xs  [sbrMaxSlots + psLookahead][64]complex64
	psL [sbrMaxSlots][64]complex64
	psR [sbrMaxSlots][64]complex64
	psV qmfRing

	ana  *qmfAnalysis
	syn  *qmfSynthesis
	dsyn *qmfBank
}

type qmfAnalysis struct {
	fft *fft
	re  [32]float32
	im  [32]float32
}

type qmfSynthesis struct {
	dct    *imdct
	re, im [64]float32
	c, s   [64]float32
}

func cis(x float64) complex128 {
	s, c := math.Sincos(x)

	return complex(c, s)
}

type qmfBank struct {
	fft  *fft
	pre  []complex64
	post []complex64
	re   []float32
	im   []float32
}

func (q *qmfBank) synthesize(x []complex64, v []float32) {
	re, im := q.re, q.im
	clear(re)
	clear(im)
	for k, c := range x {
		y := c * q.pre[k]
		re[k], im[k] = real(y), imag(y)
	}

	re, im = q.fft.inverse(re, im)

	for n := range v {
		p := q.post[n]
		v[n] = real(p)*re[n] - imag(p)*im[n]
	}
}

func newQMFSynthesis() *qmfSynthesis {
	return &qmfSynthesis{dct: newIMDCT(128, 1.0/64)}
}

var qmfAnaTw = func() (tw [6][32]float32) {
	for m := range 32 {
		c := complex64(cis(math.Pi * float64(m) / 32))
		tw[0][m], tw[1][m] = real(c), imag(c)
	}
	for k := range 32 {
		r := cis(-math.Pi * (float64(k) + 0.5) / 128)
		a, b := complex64(r), complex64(r*cis(math.Pi*float64(2*k+1)/64)*-1i)
		tw[2][k], tw[3][k] = real(a), imag(a)
		tw[4][k], tw[5][k] = real(b), imag(b)
	}

	return tw
}()

func newQMFAnalysis() *qmfAnalysis {
	return &qmfAnalysis{fft: newFFT(32)}
}

func newQMFDown() *qmfBank {
	q := &qmfBank{fft: newFFT(64), pre: make([]complex64, 32), post: make([]complex64, 64), re: make([]float32, 64), im: make([]float32, 64)}
	for k := range 32 {
		q.pre[k] = complex64(cis(-127.5*math.Pi*(float64(k)+0.5)/64) / 64)
	}
	for n := range 64 {
		q.post[n] = complex64(cis(math.Pi * float64(n) / 64))
	}

	return q
}

func (q *qmfAnalysis) analyze(u *[64]float32, out *[32]complex64) {
	qmfAnaPre(&q.re, &q.im, u, &qmfAnaTw)
	or, oi := q.fft.inverse(q.re[:], q.im[:])
	qmfAnaPost(out, (*[32]float32)(or), (*[32]float32)(oi), &qmfAnaTw)
}

func qmfAnaPreGo(re, im *[32]float32, u *[64]float32, tw *[6][32]float32) {
	for m := range 32 {
		pr, pi, ur, ui := tw[0][m], tw[1][m], u[2*m], u[2*m+1]
		re[m], im[m] = pr*ur-pi*ui, pr*ui+pi*ur
	}
}

func qmfAnaPostGo(out *[32]complex64, or, oi *[32]float32, tw *[6][32]float32) {
	for k := range 32 {
		cr, ci, dr, di := or[k], oi[k], or[31-k], oi[31-k]
		sr, si, tr, ti := cr+dr, ci-di, cr-dr, ci+di
		ar, ai, br, bi := tw[2][k], tw[3][k], tw[4][k], tw[5][k]
		out[k] = complex((ar*sr-ai*si)+(br*tr-bi*ti), (ar*si+ai*sr)+(br*ti+bi*tr))
	}
}

func (q *qmfSynthesis) synthesize(x []complex64, v []float32) {
	qmfSynPre(&q.re, &q.im, (*[64]complex64)(x))
	q.dct.dct4(q.c[:], q.re[:])
	q.dct.dct4(q.s[:], q.im[:])
	qmfSynPost((*[128]float32)(v), &q.c, &q.s)
}

func qmfSynPreGo(re, im *[64]float32, x *[64]complex64) {
	for k := range 64 {
		re[k], im[k] = real(x[k]), imag(x[63-k])
	}
}

func qmfSynPostGo(v *[128]float32, c, s *[64]float32) {
	for k := range 64 {
		ck, sk := c[k], s[k]
		if k&1 != 0 {
			sk = -sk
		}
		v[k], v[127-k] = sk-ck, ck+sk
	}
}

func newSBRState(fs, frame int) *sbrState {
	initSBRHuff()

	s := &sbrState{fs: fs, slots: 16, ana: newQMFAnalysis(), syn: newQMFSynthesis(), dsyn: newQMFDown()}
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
		if !s.hasHeader || h.geometry(&s.header) {
			t, err := newSBRTables(s.fs, &h)
			if err != nil {
				return err
			}
			s.tables = t
			s.reset = true
		} else if h.limiterBands != s.header.limiterBands {
			s.tables.buildLimiter(h.limiterBands)
		}
		s.header, s.hasHeader, s.gotHeader = h, true, true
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

func (s *sbrState) decodeEnvelopes() error {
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

		maxE, maxQ := 127, 63
		if g.ampRes {
			maxE = 63
		}
		if s.coupling && c == 1 {
			maxE, maxQ = 48, 24
			if g.ampRes {
				maxE = 24
			}
		}
		for l := range g.numEnv {
			n := t.nLow
			if g.freqRes[l] {
				n = t.nHigh
			}
			for _, e := range ch.eAbs[l][:n] {
				if e < 0 || e > maxE {
					return ErrInvalid
				}
			}
		}
		for l := range g.numNoise {
			for _, q := range ch.qAbs[l][:t.nQ] {
				if q < 0 || q > maxQ {
					return ErrInvalid
				}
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

		return nil
	}

	for c := range s.nch {
		ch := s.ch[c]
		g := &s.frames[c].grid
		a := 1.0
		if !g.ampRes {
			a = 2
		}
		for l := range g.numEnv {
			n := t.nLow
			if g.freqRes[l] {
				n = t.nHigh
			}
			for k := range n {
				ch.eOrig[l][k] = 64 * exp2Half(ch.eAbs[l][k]*int(3-a))
			}
		}
		for l := range g.numNoise {
			for k := range t.nQ {
				ch.qOrig[l][k] = exp2Half(2 * (6 - ch.qAbs[l][k]))
			}
		}
	}

	return nil
}

var exp2HalfTab = func() (t [1024]float64) {
	for i := range t {
		t[i] = math.Exp2(float64(i-512) / 2)
	}

	return t
}()

func exp2Half64(x int) float64 {
	if uint(x+512) < uint(len(exp2HalfTab)) {
		return exp2HalfTab[x+512]
	}

	return math.Exp2(float64(x) / 2)
}

func exp2Half(x int) float32 { return float32(exp2Half64(x)) }

func (s *sbrState) dequantCoupled() {
	l0, l1 := s.ch[0], s.ch[1]
	g := &s.frames[0].grid
	step := 2
	if !g.ampRes {
		step = 1
	}

	for l := range g.numEnv {
		n := s.tables.nLow
		if g.freqRes[l] {
			n = s.tables.nHigh
		}
		for k := range n {
			avg := 64 * exp2Half64(step*l0.eAbs[l][k]+2)
			ratio := exp2Half64(24 - step*l1.eAbs[l][k])
			l0.eOrig[l][k] = float32(avg / (1 + ratio))
			l1.eOrig[l][k] = float32(avg / (1 + 1/ratio))
		}
	}

	for l := range g.numNoise {
		for k := range s.tables.nQ {
			avg := exp2Half64(2 * (7 - l0.qAbs[l][k]))
			ratio := exp2Half64(2 * (12 - l1.qAbs[l][k]))
			l0.qOrig[l][k] = float32(avg / (1 + ratio))
			l1.qOrig[l][k] = float32(avg / (1 + 1/ratio))
		}
	}
}

type qmfRing struct {
	v   [2560]float32
	pos int
}

func (r *qmfRing) next(blk, size int) []float32 {
	r.pos -= blk
	if r.pos < 0 {
		r.pos += size
	}

	return r.v[r.pos : r.pos+size]
}

func (r *qmfRing) mirror(blk, size int) {
	copy(r.v[r.pos+size:r.pos+size+blk], r.v[r.pos:r.pos+blk])
}

func (ch *sbrChannel) analyze(ana *qmfAnalysis, in []float32, slots int) {
	copy(ch.xLow[:sbrHFGen], ch.xLow[2*slots:2*slots+sbrHFGen])

	u := &ch.u
	anaWin := &qmfAnaWin
	for sl := range 2 * slots {
		x := ch.anaX.next(32, 320)[:320]
		src := in[sl*32 : sl*32+32]
		for n := range 32 {
			x[31-n] = src[n] * 32768
		}
		ch.anaX.mirror(32, 320)

		qmfAnaWindow(u, x, anaWin)

		ana.analyze(u, &ch.xLow[sbrHFGen+sl])
	}
}

func (s *sbrState) synth(r *qmfRing, x *[64]complex64, out []float32, l int) {
	if s.down {
		synthesizeDown(s.dsyn, r, x, out[l*32:])
	} else {
		synthesize(s.syn, r, x, out[l*64:])
	}
}

func synthesizeDown(q *qmfBank, r *qmfRing, x *[64]complex64, out []float32) {
	v := r.next(64, 640)[:640]
	q.synthesize(x[:32], v[:64])
	r.mirror(64, 640)

	out = out[:32]
	for k := range 32 {
		var acc float32
		for n := range 5 {
			acc += v[128*n+k]*qmfWindow[2*(64*n+k)] + v[128*n+96+k]*qmfWindow[2*(64*n+32+k)]
		}
		out[k] = acc / 32768
	}
}

func synthesize(q *qmfSynthesis, r *qmfRing, x *[64]complex64, out []float32) {
	v := r.next(128, 1280)[:1280]
	q.synthesize(x[:], v[:128])
	r.mirror(128, 1280)

	qmfSynWindow(out[:64], v)
}

var qmfAnaWin = func() (w [320]float32) {
	for j := range 5 {
		for n := range 64 {
			w[64*j+n] = qmfWindow[2*n+128*j]
		}
	}

	return w
}()

func qmfAnaWindowGo(u *[64]float32, x []float32, w *[320]float32) {
	x = x[:320]
	for n := range 64 {
		u[n] = x[n]*w[n] + x[n+64]*w[n+64] + x[n+128]*w[n+128] + x[n+192]*w[n+192] + x[n+256]*w[n+256]
	}
}

func qmfSynWindowGo(out, v []float32) {
	out, v = out[:64], v[:1280]
	w := qmfWindow[:]
	for k := range 64 {
		acc := v[k]*w[k] + v[192+k]*w[64+k] +
			v[256+k]*w[128+k] + v[448+k]*w[192+k] +
			v[512+k]*w[256+k] + v[704+k]*w[320+k] +
			v[768+k]*w[384+k] + v[960+k]*w[448+k] +
			v[1024+k]*w[512+k] + v[1216+k]*w[576+k]
		out[k] = acc * (1.0 / 32768)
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

	var alpha [32][2]complex64
	pLo, pHi := 32, 0
	for pi, pn := range t.pNum {
		pLo, pHi = min(pLo, t.pStart[pi]), max(pHi, t.pStart[pi]+pn)
	}
	if pLo < pHi {
		sbrCov(&s.cov, &ch.xLow, pLo, pHi, lf)
		for p := pLo; p < pHi; p++ {
			alpha[p] = predict(&s.cov, p)
		}
	}

	g := &f.grid
	lo, hi := 2*g.tE[0], 2*g.tE[g.numEnv]
	for c := lo + sbrHFAdj; c < hi+sbrHFAdj; c++ {
		clear(ch.xHigh[c][t.kx : t.kx+t.m])
	}

	a0s, a1s := &s.a0, &s.a1
	k := t.kx
	for pi, pn := range t.pNum {
		for x := range pn {
			p := t.pStart[pi] + x

			b := bw[t.bandQ[k-t.kx]]
			a0s[k] = alpha[p][0] * complex(b, 0)
			a1s[k] = alpha[p][1] * complex(b*b, 0)
			k++
		}
	}

	for c := lo + sbrHFAdj; c < hi+sbrHFAdj; c++ {
		row, x0, x1, x2 := &ch.xHigh[c], &ch.xLow[c], &ch.xLow[c-1], &ch.xLow[c-2]
		k := t.kx
		for pi, pn := range t.pNum {
			p := t.pStart[pi]
			sbrHFRow(row[k:k+pn], x0[p:p+pn], x1[p:p+pn], x2[p:p+pn], a0s[k:k+pn], a1s[k:k+pn])
			k += pn
		}
	}
}

func sbrHFRowGo(dst, x0, x1, x2, a0, a1 []complex64) {
	x0, x1, x2 = x0[:len(dst)], x1[:len(dst)], x2[:len(dst)]
	a0, a1 = a0[:len(dst)], a1[:len(dst)]
	for i := range dst {
		ar, ai, br, bi := real(a0[i]), imag(a0[i]), real(x1[i]), imag(x1[i])
		cr, ci, dr, di := real(a1[i]), imag(a1[i]), real(x2[i]), imag(x2[i])
		pr, pi := ar*br-ai*bi, ar*bi+ai*br
		qr, qi := cr*dr-ci*di, cr*di+ci*dr
		dst[i] = complex(real(x0[i])+pr+qr, imag(x0[i])+pi+qi)
	}
}

func sbrGainRowGo(dst, x []complex64, g, q []float32, noise []complex64) {
	x, g, q, noise = x[:len(dst)], g[:len(dst)], q[:len(dst)], noise[:len(dst)]
	for j := range dst {
		dst[j] = complex(real(x[j])*g[j]+real(noise[j])*q[j], imag(x[j])*g[j]+imag(noise[j])*q[j])
	}
}

var sbrNoise2 = func() (n [1024]complex64) {
	copy(n[:512], sbrNoise[:])
	copy(n[512:], sbrNoise[:])

	return n
}()

func sbrCovGo(cov *[8][32]float64, xl *[sbrCols][32]complex64, lo, hi, lf int) {
	for k := lo; k < hi; k++ {
		var r01, i01, r02, i02, r11, r12, i12, r22 float64
		x1r, x1i := float64(real(xl[sbrHFAdj-1][k])), float64(imag(xl[sbrHFAdj-1][k]))
		x2r, x2i := float64(real(xl[sbrHFAdj-2][k])), float64(imag(xl[sbrHFAdj-2][k]))
		for n := range lf + 6 {
			c := xl[n+sbrHFAdj][k]
			x0r, x0i := float64(real(c)), float64(imag(c))
			r01 += x0r*x1r + x0i*x1i
			i01 += x0i*x1r - x0r*x1i
			r02 += x0r*x2r + x0i*x2i
			i02 += x0i*x2r - x0r*x2i
			r11 += x1r*x1r + x1i*x1i
			r12 += x1r*x2r + x1i*x2i
			i12 += x1i*x2r - x1r*x2i
			r22 += x2r*x2r + x2i*x2i
			x2r, x2i = x1r, x1i
			x1r, x1i = x0r, x0i
		}
		cov[0][k], cov[1][k], cov[2][k], cov[3][k] = r01, i01, r02, i02
		cov[4][k], cov[5][k], cov[6][k], cov[7][k] = r11, r12, i12, r22
	}
}

func predict(cov *[8][32]float64, k int) [2]complex64 {
	r01, i01, r02, i02 := cov[0][k], cov[1][k], cov[2][k], cov[3][k]
	r11, r12, i12, r22 := cov[4][k], cov[5][k], cov[6][k], cov[7][k]

	var a0r, a0i, a1r, a1i float64
	if d := r22*r11 - (r12*r12+i12*i12)/(1+1e-6); d != 0 {
		a1r = (r01*r12 - i01*i12 - r02*r11) / d
		a1i = (r01*i12 + i01*r12 - i02*r11) / d
	}
	if r11 != 0 {
		a0r = -(r01 + a1r*r12 + a1i*i12) / r11
		a0i = -(i01 + a1i*r12 - a1r*i12) / r11
	}

	if a0r*a0r+a0i*a0i >= 16 || a1r*a1r+a1i*a1i >= 16 {
		return [2]complex64{}
	}

	return [2]complex64{complex(float32(a0r), float32(a0i)), complex(float32(a1r), float32(a1i))}
}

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
		if g.numNoise == 2 && g.tE[l] >= g.tQmid {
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
			sum := eCurr[l][:m]
			for c := lo; c < hi; c++ {
				for i, v := range ch.xHigh[c][kx : kx+m] {
					sum[i] += real(v)*real(v) + imag(v)*imag(v)
				}
			}
			for i := range sum {
				sum[i] /= width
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
	gBoost, qBoost := &s.gBoost, &s.qBoost
	for l := range le {
		clear(gBoost[l][:])
		clear(qBoost[l][:])
	}
	var sBoost [sbrMaxEnv][sbrMaxBands]float32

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

	i0, iEnd := 2*g.tE[0], 2*g.tE[le]
	n := iEnd - i0

	gPtr, qPtr := &s.gPtr, &s.qPtr
	for j := range 4 {
		if ch.haveTail {
			gPtr[j], qPtr[j] = &ch.gTail[j], &ch.qTail[j]
		} else {
			gPtr[j], qPtr[j] = &gBoost[0], &qBoost[0]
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
		gPtr[c+4], qPtr[c+4] = &gBoost[l], &qBoost[l]
	}

	y := &ch.ys[ch.yi]
	for c := range i0 + sbrHFAdj {
		clear(y[c][:])
	}
	for c := iEnd + sbrHFAdj; c < sbrCols; c++ {
		clear(y[c][:])
	}

	var sines [sbrMaxEnv]bool
	for l := range le {
		quiet := l == g.lA || l == laPrev
		for j := range m {
			sines[l] = sines[l] || sIndex[l][j]
			q := qBoost[l][j]
			if quiet || sBoost[l][j] != 0 {
				q = 0
			}
			s.qEff[l][j] = q
		}
	}

	fSine := ch.indexSine
	for c := range n {
		i := i0 + c
		l := env(i)
		col := i + sbrHFAdj
		quiet := l == g.lA || l == laPrev
		fSine = (ch.indexSine + c) % 4
		phi := sbrPhi[fSine]

		gRow, qRow := gBoost[l][:m], s.qEff[l][:m]
		switch {
		case quiet:
			qRow = s.zero[:m]
		case !h.smoothingMode:
			gRow, qRow = s.gRow[:m], s.qRow[:m]
			gp, qp := gPtr[c:c+5], qPtr[c:c+5]
			sbrSmoothRow(gRow, gp[4][:m], gp[3][:m], gp[2][:m], gp[1][:m], gp[0][:m])
			sbrSmoothRow(qRow, qp[4][:m], qp[3][:m], qp[2][:m], qp[1][:m], qp[0][:m])
			if sines[l] {
				for j, v := range sBoost[l][:m] {
					if v != 0 {
						qRow[j] = 0
					}
				}
			}
		}

		start := (ch.indexNoise + c*m + 1) % 512
		sbrGainRow(y[col][kx:kx+m], ch.xHigh[col][kx:kx+m], gRow, qRow, sbrNoise2[start:start+m])

		if sines[l] {
			for j := range m {
				if !sIndex[l][j] {
					continue
				}
				k := kx + j
				sv := sBoost[l][j]
				alt := float32(1)
				if k%2 == 1 {
					alt = -1
				}
				y[col][k] += complex(sv*real(phi), sv*alt*imag(phi))
			}
		}
	}

	if n > 0 {
		ch.indexNoise = (ch.indexNoise + n*m) % 512
		ch.indexSine = (fSine + 1) % 4
	}

	for j := range 4 {
		ch.gTail[j], ch.qTail[j] = *gPtr[n+j], *qPtr[n+j]
	}
	ch.haveTail = true

	ch.sIndexPrev = sIndex[le-1]
	ch.envKxPrev = kx
	ch.laPrev = g.lA
	ch.lePrev = le
}

func sqrt32(x float32) float32 { return float32(math.Sqrt(float64(x))) }

func sbrSmoothRowGo(dst, r0, r1, r2, r3, r4 []float32) {
	n := len(dst)
	r0, r1, r2, r3, r4 = r0[:n], r1[:n], r2[:n], r3[:n], r4[:n]
	h0, h1, h2, h3, h4 := sbrHSmooth[0], sbrHSmooth[1], sbrHSmooth[2], sbrHSmooth[3], sbrHSmooth[4]
	for j := range dst {
		dst[j] = r0[j]*h0 + r1[j]*h1 + r2[j]*h2 + r3[j]*h3 + r4[j]*h4
	}
}

func (s *sbrState) process(c int, in, out, right []float32) {
	ch := s.channel(c)
	lf := 2 * s.slots

	ch.analyze(s.ana, in, s.slots)

	kx := 32
	if s.valid {
		kx = s.tables.kx
	}
	for c := sbrHFGen; c < sbrHFGen+lf; c++ {
		clear(ch.xLow[c][kx:])
	}

	xs := &s.xs
	top := 0
	if !s.valid {
		for l := range lf {
			xs[l] = [64]complex64{}
			copy(xs[l][:32], ch.xLow[l+sbrHFAdj][:])
		}
		prev := &ch.ys[1-ch.yi]
		for c := range prev {
			clear(prev[c][:])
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
			y := &ch.ys[ch.yi][l+sbrHFAdj]
			if l < lTemp {
				kxc, mc = ch.kxPrev, ch.mPrev
				y = &ch.ys[1-ch.yi][l+sbrHFAdj+lf]
			}
			copy(x[:min(kxc, 32)], ch.xLow[l+sbrHFAdj][:min(kxc, 32)])
			copy(x[kxc:min(kxc+mc, 64)], y[kxc:min(kxc+mc, 64)])
		}

		ch.yi ^= 1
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
