package aac

import (
	"math"
	"sync"
)

const (
	psLookahead = 6
	psMaxEnv    = 5
	psMaxPar    = 34
	psMaxHyb    = 91
	psAllpass34 = 50
)

type psConfig struct {
	iid     bool
	iidMode int
	icc     bool
	iccMode int
	ext     bool
}

var (
	psNrPar      = [6]int{10, 20, 34, 10, 20, 34}
	psNrIPDPar   = [6]int{5, 11, 17, 5, 11, 17}
	psNumEnvTab  = [2][4]int{{0, 1, 2, 4}, {1, 2, 3, 4}}
	psIIDCoarse  = [15]float64{-25, -18, -14, -10, -7, -4, -2, 0, 2, 4, 7, 10, 14, 18, 25}
	psIIDFine    = [31]float64{-50, -45, -40, -35, -30, -25, -22, -19, -16, -13, -10, -8, -6, -4, -2, 0, 2, 4, 6, 8, 10, 13, 16, 19, 22, 25, 30, 35, 40, 45, 50}
	psICCRho     = [8]float64{1, 0.937, 0.84118, 0.60092, 0.36764, 0, -0.589, -1}
	psHuffOnce   sync.Once
	psHuffTables [10]huffTable
)

const (
	psIIDDF = iota
	psIIDDT
	psIIDFineDF
	psIIDFineDT
	psICCDF
	psICCDT
	psIPDDF
	psIPDDT
	psOPDDF
	psOPDDT
)

func (c *psConfig) nrIID() int {
	if !c.iid {
		return 0
	}

	return psNrPar[c.iidMode]
}

func (c *psConfig) nrICC() int {
	if !c.icc {
		return 0
	}

	return psNrPar[c.iccMode]
}

func (c *psConfig) nrIPD() int {
	if !c.iid {
		return 0
	}

	return psNrIPDPar[c.iidMode]
}

func (c *psConfig) bands34() bool {
	return c.iid && c.iidMode%3 == 2 || c.icc && c.iccMode%3 == 2
}

type psFrame struct {
	cfg    psConfig
	class  bool
	numEnv int
	border [psMaxEnv]int
	ipdopd bool
	iidDt  [psMaxEnv]bool
	iccDt  [psMaxEnv]bool
	ipdDt  [psMaxEnv]bool
	opdDt  [psMaxEnv]bool
	iid    [psMaxEnv][psMaxPar]int
	icc    [psMaxEnv][psMaxPar]int
	ipd    [psMaxEnv][psMaxPar]int
	opd    [psMaxEnv][psMaxPar]int
}

type psHybrid struct {
	split int
	off   int
	nb    int
	hist  [5][psLookahead]complex64
	filt  [5][12][13]complex64
	q     [5]int
	dest  [5][12]int
	buf   [psLookahead + sbrMaxSlots + psLookahead]complex64
	out   [sbrMaxSlots]complex64
}

type psAllpass struct {
	c   [4 * psAllpass34]complex64
	a   [3 * psAllpass34]float32
	in2 [2][psAllpass34]complex64
	w0  [3][psAllpass34]complex64
	w1  [4][psAllpass34]complex64
	w2  [5][psAllpass34]complex64
	pos [4]int
}

type psState struct {
	cfg     psConfig
	haveCfg bool
	active  bool
	hadPS   bool
	is34    bool

	frame psFrame

	iidPrev, iccPrev, ipdPrev, opdPrev [psMaxPar]int
	iidN, iccN, ipdN, opdN             int

	hyb psHybrid

	ap        psAllpass
	delay     [14][psMaxHyb]complex64
	delayPos  int
	peakDecay [psMaxPar]float32
	smoothNrg [psMaxPar]float32
	smoothPk  [psMaxPar]float32

	hPrev   [psMaxPar][4]complex64
	ipdHist [2][psMaxPar]float64
	opdHist [2][psMaxPar]float64

	s, d, l, r [sbrMaxSlots][psMaxHyb]complex64
	ratio      [psMaxHyb]float32
	hf, hd     [4 * psMaxHyb]complex64
}

func initPSHuff() {
	psHuffOnce.Do(func() {
		for i, cb := range psCodebooks {
			psHuffTables[i] = buildHuff(cb.lens, cb.codes)
		}
	})
}

func newPSState() *psState {
	initPSHuff()

	p := &psState{}
	p.configure(false)
	for b := range p.hPrev {
		p.hPrev[b] = [4]complex64{1, 1, 0, 0}
	}

	return p
}

var (
	psBK20 = [71]uint8{1, 0, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 14, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17, 17, 17,
		18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18,
		19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19, 19}
	psBK34 = [91]uint8{0, 1, 2, 3, 4, 5, 6, 6, 7, 2, 1, 0, 10, 10, 4, 5, 6, 7, 8, 9, 10, 11, 12, 9, 14, 11, 12, 13, 14, 15, 16, 13,
		16, 17, 18, 19, 20, 21, 22, 22, 23, 23, 24, 24, 25, 25, 26, 26, 27, 27, 27, 28, 28, 28, 29, 29, 29, 30, 30, 30,
		31, 31, 31, 31, 32, 32, 32, 32, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33}
	psFCenter20 = [10]float64{-3.0 / 8, -1.0 / 8, 1.0 / 8, 3.0 / 8, 5.0 / 8, 7.0 / 8, 5.0 / 4, 7.0 / 4, 9.0 / 4, 11.0 / 4}
	psFCenter34 = [32]float64{1.0 / 12, 3.0 / 12, 5.0 / 12, 7.0 / 12, 9.0 / 12, 11.0 / 12, 13.0 / 12, 15.0 / 12, 17.0 / 12, -5.0 / 12, -3.0 / 12, -1.0 / 12,
		17.0 / 8, 19.0 / 8, 5.0 / 8, 7.0 / 8, 9.0 / 8, 11.0 / 8, 13.0 / 8, 15.0 / 8, 9.0 / 4, 11.0 / 4, 13.0 / 4, 7.0 / 4,
		17.0 / 4, 11.0 / 4, 13.0 / 4, 15.0 / 4, 17.0 / 4, 19.0 / 4, 21.0 / 4, 15.0 / 4}
	psAllpassA = [3]float64{0.65143905753106, 0.56471812200776, 0.48954165955695}
	psQFract   = [3]float64{0.43, 0.75, 0.347}
)

func (p *psState) bk() []uint8 {
	if p.is34 {
		return psBK34[:]
	}

	return psBK20[:]
}

func (p *psState) nrPar() int {
	if p.is34 {
		return 34
	}

	return 20
}

func (p *psState) consts() (nb, decayCut, nAllpass, shortBand int) {
	if p.is34 {
		return 91, 32, 50, 62
	}

	return 71, 10, 30, 42
}

func (p *psState) configure(is34 bool) {
	p.is34 = is34
	h := &p.hyb

	if is34 {
		h.split, h.off, h.nb = 5, 32, 91
		h.q = [5]int{12, 8, 4, 4, 4}
	} else {
		h.split, h.off, h.nb = 3, 10, 71
		h.q = [5]int{8, 2, 2}
	}

	protos := [][13]float32{psG0Q8, psG12Q2, psG12Q2}
	if is34 {
		protos = [][13]float32{psG0Q12, psG1Q8, psG234Q4, psG234Q4, psG234Q4}
	}

	for b := range h.split {
		q := h.q[b]
		typeA := is34 || b == 0
		for k := range q {
			for m := range 13 {
				g := float64(protos[b][m])
				if typeA {
					a := 2 * math.Pi / float64(q) * (float64(k) + 0.5) * float64(m-6)
					h.filt[b][k][m] = complex64(complex(g*math.Cos(a), g*math.Sin(a)))
				} else {
					a := 2 * math.Pi * float64(k) / float64(q) * float64(m-6)
					h.filt[b][k][m] = complex(float32(g*math.Cos(a)), 0)
				}
			}

			switch {
			case is34:
				h.dest[b][k] = [5]int{0, 12, 20, 24, 28}[b] + k
			case b == 0:
				h.dest[b][k] = [8]int{2, 3, 4, 5, 5, 4, 0, 1}[k]
			case b == 1:
				h.dest[b][k] = [2]int{7, 6}[k]
			default:
				h.dest[b][k] = 8 + k
			}
		}
	}

	_, cut, nAll, _ := p.consts()
	for k := range nAll {
		f := float64(k) + 0.5 - 7
		if is34 {
			f = float64(k) + 0.5 - 27
			if k < len(psFCenter34) {
				f = psFCenter34[k]
			}
		} else if k < len(psFCenter20) {
			f = psFCenter20[k]
		}

		p.ap.c[k] = complex64(cis(-math.Pi * 0.39 * f))
		g := 1.0
		if k > cut {
			g = max(1-0.05*float64(k-cut), 0)
		}
		for m := range 3 {
			p.ap.c[(1+m)*psAllpass34+k] = complex64(cis(-math.Pi * psQFract[m] * f))
			p.ap.a[m*psAllpass34+k] = float32(psAllpassA[m]) * float32(g)
		}
	}

	p.ap.in2 = [2][psAllpass34]complex64{}
	p.ap.w0 = [3][psAllpass34]complex64{}
	p.ap.w1 = [4][psAllpass34]complex64{}
	p.ap.w2 = [5][psAllpass34]complex64{}
	p.ap.pos = [4]int{}
	p.delay = [14][psMaxHyb]complex64{}
	p.delayPos = 0
	p.peakDecay = [psMaxPar]float32{}
	p.smoothNrg = [psMaxPar]float32{}
	p.smoothPk = [psMaxPar]float32{}
}

func (b *bitReader) psHuff(t, lav int) (int, bool) {
	v, ok := b.huff(&psHuffTables[t])

	return v - lav, ok
}

func (p *psState) parse(data []byte, bits int) (bool, error) {
	var br bitReader
	br.init(data)

	f := &p.frame
	if br.bit() {
		var c psConfig
		if c.iid = br.bit(); c.iid {
			c.iidMode = int(br.read(3))
		}
		if c.icc = br.bit(); c.icc {
			c.iccMode = int(br.read(3))
		}
		c.ext = br.bit()
		if c.iidMode > 5 || c.iccMode > 5 {
			return false, ErrInvalid
		}
		p.cfg, p.haveCfg = c, true
	}

	if !p.haveCfg {
		return false, nil
	}

	c := &p.cfg
	f.cfg = *c
	f.class = br.bit()
	f.numEnv = psNumEnvTab[b2i(f.class)][br.read(2)]
	if f.class {
		for e := range f.numEnv {
			f.border[e] = int(br.read(5))
			if e > 0 && f.border[e] < f.border[e-1] {
				return false, ErrInvalid
			}
		}
	}

	read := func(dt *[psMaxEnv]bool, vals *[psMaxEnv][psMaxPar]int, n, df, tt, lav int) error {
		for e := range f.numEnv {
			dt[e] = br.bit()
			t := df
			if dt[e] {
				t = tt
			}
			for b := range n {
				v, ok := br.psHuff(t, lav)
				if !ok {
					return ErrInvalid
				}
				vals[e][b] = v
			}
		}

		return nil
	}

	if c.iid {
		df, dt, lav := psIIDDF, psIIDDT, 14
		if c.iidMode >= 3 {
			df, dt, lav = psIIDFineDF, psIIDFineDT, 30
		}
		if err := read(&f.iidDt, &f.iid, c.nrIID(), df, dt, lav); err != nil {
			return false, err
		}
	}

	if c.icc {
		if err := read(&f.iccDt, &f.icc, c.nrICC(), psICCDF, psICCDT, 7); err != nil {
			return false, err
		}
	}

	f.ipdopd = false
	if c.ext {
		n := int(br.read(4))
		if n == 15 {
			n += int(br.read(8))
		}
		left := 8 * n
		for left > 7 {
			id := br.read(2)
			left -= 2
			if id != 0 {
				br.skipBits(left)
				left = 0
				break
			}

			start := br.pos()
			if f.ipdopd = br.bit(); f.ipdopd {
				for e := range f.numEnv {
					f.ipdDt[e] = br.bit()
					t := psIPDDF
					if f.ipdDt[e] {
						t = psIPDDT
					}
					for b := range c.nrIPD() {
						v, ok := br.psHuff(t, 0)
						if !ok {
							return false, ErrInvalid
						}
						f.ipd[e][b] = v
					}

					f.opdDt[e] = br.bit()
					t = psOPDDF
					if f.opdDt[e] {
						t = psOPDDT
					}
					for b := range c.nrIPD() {
						v, ok := br.psHuff(t, 0)
						if !ok {
							return false, ErrInvalid
						}
						f.opd[e][b] = v
					}
				}
			}
			br.read(1)
			left -= br.pos() - start
		}
		if left < 0 {
			return false, ErrInvalid
		}
		br.skipBits(left)
	}

	if br.pos() > bits {
		return false, ErrInvalid
	}

	return true, nil
}

func b2i(b bool) int {
	if b {
		return 1
	}

	return 0
}

func psResolve(dt *[psMaxEnv]bool, vals *[psMaxEnv][psMaxPar]int, numEnv, nr int, prev *[psMaxPar]int, prevN *int, lo, hi int, wrap bool) {
	if nr == 0 {
		*prevN = 0
		return
	}

	for e := range numEnv {
		var ref []int
		switch {
		case e > 0:
			ref = vals[e-1][:nr]
		case *prevN == nr:
			ref = prev[:nr]
		}

		acc := 0
		for b := range nr {
			if dt[e] {
				acc = 0
				if ref != nil {
					acc = ref[b]
				}
			}
			acc += vals[e][b]
			if wrap {
				acc &= 7
			} else {
				acc = max(lo, min(hi, acc))
			}
			vals[e][b] = acc
		}
	}

	if numEnv > 0 {
		copy(prev[:], vals[numEnv-1][:nr])
		*prevN = nr
	}
}

func psMap(v []int, target int, out []int) {
	switch {
	case len(v) == target:
		copy(out, v)
	case len(v) == 10 && target == 20:
		for k := range 20 {
			out[k] = v[k/2]
		}
	case target == 34:
		var v20 [20]int
		if len(v) == 10 {
			for k := range 20 {
				v20[k] = v[k/2]
			}
		} else {
			copy(v20[:], v)
		}
		for k, m := range psMap20To34 {
			out[k] = m.apply(v20[:])
		}
	case len(v) == 34 && target == 20:
		for k, m := range psMap34To20 {
			out[k] = m.apply(v)
		}
	}
}

type psMapSrc struct {
	kind       int
	a, b, c, d int
}

func (m psMapSrc) apply(v []int) int {
	switch m.kind {
	case 1:
		return (v[m.a] + v[m.b]) / 2
	case 2:
		return (v[m.a] + v[m.b] + v[m.c] + v[m.d]) / 4
	case 3:
		return (2*v[m.a] + v[m.b]) / 3
	case 4:
		return (v[m.a] + 2*v[m.b]) / 3
	}

	return v[m.a]
}

func (m psMapSrc) applyF(v []float32) float32 {
	switch m.kind {
	case 1:
		return (v[m.a] + v[m.b]) / 2
	case 2:
		return (v[m.a] + v[m.b] + v[m.c] + v[m.d]) / 4
	case 3:
		return (2*v[m.a] + v[m.b]) / 3
	case 4:
		return (v[m.a] + 2*v[m.b]) / 3
	}

	return v[m.a]
}

func ms(a int) psMapSrc { return psMapSrc{a: a} }

var psMap20To34 = [34]psMapSrc{
	ms(0), {kind: 1, a: 0, b: 1}, ms(1), ms(2), {kind: 1, a: 2, b: 3}, ms(3), ms(4), ms(4), ms(5), ms(5),
	ms(6), ms(7), ms(8), ms(8), ms(9), ms(9), ms(10), ms(11), ms(12), ms(13), ms(14), ms(14), ms(15), ms(15),
	ms(16), ms(16), ms(17), ms(17), ms(18), ms(18), ms(18), ms(18), ms(19), ms(19),
}

var psMap34To20 = [20]psMapSrc{
	{kind: 3, a: 0, b: 1}, {kind: 4, a: 1, b: 2}, {kind: 3, a: 3, b: 4}, {kind: 4, a: 4, b: 5},
	{kind: 1, a: 6, b: 7}, {kind: 1, a: 8, b: 9}, ms(10), ms(11), {kind: 1, a: 12, b: 13}, {kind: 1, a: 14, b: 15},
	ms(16), ms(17), ms(18), ms(19), {kind: 1, a: 20, b: 21}, {kind: 1, a: 22, b: 23}, {kind: 1, a: 24, b: 25},
	{kind: 1, a: 26, b: 27}, {kind: 2, a: 28, b: 29, c: 30, d: 31}, {kind: 1, a: 32, b: 33},
}

func (p *psState) switchBands(is34 bool) {
	from, to := 20, 34
	if !is34 {
		from, to = 34, 20
	}

	var h [psMaxPar][4]complex64
	for c := range 4 {
		var re, im [psMaxPar]float32
		for b := range from {
			re[b], im[b] = real(p.hPrev[b][c]), imag(p.hPrev[b][c])
		}
		for b := range to {
			var m psMapSrc
			if is34 {
				m = psMap20To34[b]
			} else {
				m = psMap34To20[b]
			}
			h[b][c] = complex(m.applyF(re[:from]), m.applyF(im[:from]))
		}
	}
	p.hPrev = h
	p.ipdHist = [2][psMaxPar]float64{}
	p.opdHist = [2][psMaxPar]float64{}

	p.configure(is34)
}

func (p *psState) process(x *[sbrMaxSlots + psLookahead][64]complex64, lf int, present bool, top int, left, right [][64]complex64) bool {
	if present {
		p.active = true
	}
	if !p.haveCfg || !p.active {
		p.hadPS = present
		return false
	}

	if is34 := p.cfg.bands34(); is34 != p.is34 {
		p.switchBands(is34)
	}

	nb, _, nAll, _ := p.consts()
	kmax := 0
	if p.hadPS {
		off := 7
		if p.is34 {
			off = 27
		}
		kmax = min(top+off, nb)
	}
	if kmax < nAll {
		ap := &p.ap
		for i := range ap.in2 {
			clear(ap.in2[i][kmax:nAll])
		}
		for i := range ap.w0 {
			clear(ap.w0[i][kmax:nAll])
		}
		for i := range ap.w1 {
			clear(ap.w1[i][kmax:nAll])
		}
		for i := range ap.w2 {
			clear(ap.w2[i][kmax:nAll])
		}
	}
	for i := range p.delay {
		clear(p.delay[i][max(kmax, nAll):nb])
	}

	f := &p.frame
	if !present {
		f.numEnv = 0
	} else {
		c := &f.cfg
		bound := 7
		if c.iidMode >= 3 {
			bound = 15
		}
		psResolve(&f.iidDt, &f.iid, f.numEnv, c.nrIID(), &p.iidPrev, &p.iidN, -bound, bound, false)
		psResolve(&f.iccDt, &f.icc, f.numEnv, c.nrICC(), &p.iccPrev, &p.iccN, 0, 7, false)
		if f.ipdopd {
			psResolve(&f.ipdDt, &f.ipd, f.numEnv, c.nrIPD(), &p.ipdPrev, &p.ipdN, 0, 0, true)
			psResolve(&f.opdDt, &f.opd, f.numEnv, c.nrIPD(), &p.opdPrev, &p.opdN, 0, 0, true)
		} else {
			p.ipdN, p.opdN = 0, 0
		}
	}

	p.hybridAnalysis(x, lf)
	p.decorrelate(lf)
	p.mix(lf)
	p.hybridSynthesis(lf, left, right)

	p.hadPS = present

	return true
}

func (p *psState) hybridAnalysis(x *[sbrMaxSlots + psLookahead][64]complex64, lf int) {
	h := &p.hyb

	for n := range lf {
		row := &p.s[n]
		clear(row[:h.nb])
		for k := h.split; k < 64; k++ {
			row[h.off+k-h.split] = x[n][k]
		}
	}

	buf, out := &h.buf, h.out[:lf]
	for b := range h.split {
		copy(buf[:psLookahead], h.hist[b][:])
		for j := range lf + psLookahead {
			buf[psLookahead+j] = x[j][b]
		}

		for q := range h.q[b] {
			psHybridFIR(out, buf[:lf+12], &h.filt[b][q])
			dst := h.dest[b][q]
			for n, v := range out {
				p.s[n][dst] += v
			}
		}
	}

	for b := range h.hist {
		for j := range psLookahead {
			h.hist[b][j] = x[lf-psLookahead+j][b]
		}
	}
}

func (p *psState) decorrelate(lf int) {
	nb, _, nAll, short := p.consts()
	bk := p.bk()[:nb]
	np := p.nrPar()
	ap := &p.ap
	rk := p.ratio[:nb]

	for n := range lf {
		row := p.s[n][:nb]

		var pw [psMaxPar]float32
		for k, v := range row {
			pw[bk[k]] += real(v)*real(v) + imag(v)*imag(v)
		}

		var r [psMaxPar]float32
		for i := range np {
			pk := max(0.76592833836465*p.peakDecay[i], pw[i])
			p.peakDecay[i] = pk
			p.smoothNrg[i] += 0.25 * (pw[i] - p.smoothNrg[i])
			p.smoothPk[i] += 0.25 * (pk - pw[i] - p.smoothPk[i])
			r[i] = 1
			if 1.5*p.smoothPk[i] > p.smoothNrg[i] {
				r[i] = p.smoothNrg[i] / (1.5 * p.smoothPk[i])
			}
		}
		for k, b := range bk {
			rk[k] = r[b]
		}

		d := p.d[n][:nb]
		psAllpassRow(d[:nAll], row[:nAll], ap.in2[ap.pos[0]][:nAll], ap.w0[ap.pos[1]][:nAll], ap.w1[ap.pos[2]][:nAll], ap.w2[ap.pos[3]][:nAll], ap.c[:], ap.a[:], rk[:nAll])
		ap.pos[0] ^= 1
		if ap.pos[1]++; ap.pos[1] == 3 {
			ap.pos[1] = 0
		}
		if ap.pos[2]++; ap.pos[2] == 4 {
			ap.pos[2] = 0
		}
		if ap.pos[3]++; ap.pos[3] == 5 {
			ap.pos[3] = 0
		}

		line := &p.delay[p.delayPos]
		for k := nAll; k < short; k++ {
			d[k] = scale(line[k], rk[k])
			line[k] = row[k]
		}
		if p.delayPos++; p.delayPos == 14 {
			p.delayPos = 0
		}
		line = &p.delay[0]
		for k := short; k < nb; k++ {
			d[k] = scale(line[k], rk[k])
			line[k] = row[k]
		}
	}
}

func psAllpassRowGo(d, x, in2, w0, w1, w2, c []complex64, a, r []float32) {
	x, in2, r = x[:len(d)], in2[:len(d)], r[:len(d)]
	w0, w1, w2 = w0[:len(d)], w1[:len(d)], w2[:len(d)]
	for k := range d {
		u := cmul(c[k], in2[k])
		in2[k] = x[k]
		u, w0[k] = psAllpassStage(u, w0[k], c[psAllpass34+k], a[k])
		u, w1[k] = psAllpassStage(u, w1[k], c[2*psAllpass34+k], a[psAllpass34+k])
		u, w2[k] = psAllpassStage(u, w2[k], c[3*psAllpass34+k], a[2*psAllpass34+k])
		d[k] = scale(u, r[k])
	}
}

func psHybridFIRGo(out, buf []complex64, flt *[13]complex64) {
	buf = buf[:len(out)+12]
	for n := range out {
		var acc complex64
		for m, f := range flt {
			acc += cmul(f, buf[n+12-m])
		}
		out[n] = acc
	}
}

func psAllpassStage(u, w, q complex64, a float32) (complex64, complex64) {
	qw := cmul(q, w)
	wn := u + scale(qw, a)

	return qw - scale(wn, a), wn
}

func cmul(a, b complex64) complex64 {
	ar, ai, br, bi := real(a), imag(a), real(b), imag(b)

	return complex(ar*br-ai*bi, ar*bi+ai*br)
}

func scale(c complex64, a float32) complex64 {
	return complex(real(c)*a, imag(c)*a)
}

var psMixTab = func() (t [2][2][31][8][4]float32) {
	for rb := range 2 {
		for fine, vals := range [][]float64{psIIDCoarse[:], psIIDFine[:]} {
			for i, db := range vals {
				for j, rho := range psICCRho {
					cc := math.Pow(10, db/20)
					h := psMixRa(cc, rho)
					if rb == 1 {
						h = psMixRb(cc, rho)
					}
					for k := range 4 {
						t[rb][fine][i][j][k] = float32(h[k])
					}
				}
			}
		}
	}

	return t
}()

func psMixRa(c, rho float64) [4]float64 {
	den := math.Sqrt(1 + c*c)
	c1 := math.Sqrt2 / den
	c2 := math.Sqrt2 * c / den
	alpha := 0.5 * math.Acos(max(-1, min(1, rho)))
	beta := alpha * (c1 - c2) / math.Sqrt2

	return [4]float64{math.Cos(alpha+beta) * c2, math.Cos(beta-alpha) * c1, math.Sin(alpha+beta) * c2, math.Sin(beta-alpha) * c1}
}

func psMixRb(c, rho float64) [4]float64 {
	rho = max(rho, 0.05)
	alpha := math.Pi / 4
	if math.Abs(c-1) >= 1e-12 {
		alpha = 0.5 * math.Atan(2*c*rho/(c*c-1))
	}
	alpha -= math.Floor(alpha/(math.Pi/2)) * (math.Pi / 2)
	mu := 1 + (4*rho*rho-4)/((c+1/c)*(c+1/c))
	sm := math.Sqrt(max(mu, 0))
	gamma := math.Atan(math.Sqrt(max((1-sm)/(1+sm), 0)))

	return [4]float64{
		math.Sqrt2 * math.Cos(alpha) * math.Cos(gamma),
		math.Sqrt2 * math.Sin(alpha) * math.Cos(gamma),
		-math.Sqrt2 * math.Sin(alpha) * math.Sin(gamma),
		math.Sqrt2 * math.Cos(alpha) * math.Sin(gamma),
	}
}

func (p *psState) envelope(e int, out *[psMaxPar][4]complex64) {
	f := &p.frame
	c := &f.cfg
	nb := p.nrPar()

	var iid, icc [psMaxPar]int
	if n := c.nrIID(); n > 0 {
		psMap(f.iid[e][:n], nb, iid[:nb])
	}
	if n := c.nrICC(); n > 0 {
		psMap(f.icc[e][:n], nb, icc[:nb])
	}

	rb, fine, off := 0, 0, 7
	if c.iccMode >= 3 {
		rb = 1
	}
	if c.iidMode >= 3 {
		fine, off = 1, 15
	}
	tab := &psMixTab[rb][fine]
	for b := range nb {
		h := &tab[iid[b]+off][icc[b]]
		for i := range 4 {
			out[b][i] = complex(h[i], 0)
		}
	}

	if !f.ipdopd {
		return
	}

	native := [3]int{10, 20, 34}[c.iidMode%3]
	nr := c.nrIPD()
	var ipdFull, opdFull, ipd, opd [psMaxPar]int
	copy(ipdFull[:nr], f.ipd[e][:nr])
	copy(opdFull[:nr], f.opd[e][:nr])
	psMap(ipdFull[:native], nb, ipd[:nb])
	psMap(opdFull[:native], nb, opd[:nb])

	for b := range nb {
		smooth := func(hist *[2][psMaxPar]float64, cur float64) float64 {
			z := 0.25*cis(hist[0][b]) + 0.5*cis(hist[1][b]) + cis(cur)
			return math.Atan2(imag(z), real(z))
		}

		ic, oc := float64(ipd[b])*math.Pi/4, float64(opd[b])*math.Pi/4
		phiOPD := smooth(&p.opdHist, oc)
		phiIPD := smooth(&p.ipdHist, ic)
		r1 := complex64(cis(phiOPD))
		r2 := complex64(cis(phiOPD - phiIPD))
		out[b][0] *= r1
		out[b][2] *= r1
		out[b][1] *= r2
		out[b][3] *= r2

		p.ipdHist[0][b], p.ipdHist[1][b] = p.ipdHist[1][b], ic
		p.opdHist[0][b], p.opdHist[1][b] = p.opdHist[1][b], oc
	}
}

func (p *psState) mix(lf int) {
	f := &p.frame
	if f.numEnv == 0 {
		p.expand(&p.hPrev, &p.hPrev)
		p.mixSlots(0, lf, -1, 0)

		return
	}

	from := p.hPrev
	nFrom := -1
	for e := range f.numEnv {
		ne := lf*(e+1)/f.numEnv - 1
		if f.class {
			ne = min(f.border[e], lf-1)
		}

		var to [psMaxPar][4]complex64
		p.envelope(e, &to)

		p.expand(&from, &to)
		p.mixSlots(max(nFrom+1, 0), min(ne, lf-1)+1, nFrom, float32(max(ne-nFrom, 1)))
		from, nFrom = to, ne
	}
	if nFrom+1 < lf {
		p.expand(&from, &from)
		p.mixSlots(max(nFrom+1, 0), lf, -1, 0)
	}
	p.hPrev = from
}

func (p *psState) expand(from, to *[psMaxPar][4]complex64) {
	nh, _, _, _ := p.consts()
	bk := p.bk()[:nh]
	for k, b := range bk {
		conj := conjBand(p.is34, k)
		for c := range 4 {
			v, d := from[b][c], to[b][c]-from[b][c]
			if conj {
				v, d = complex(real(v), -imag(v)), complex(real(d), -imag(d))
			}
			p.hf[c*psMaxHyb+k], p.hd[c*psMaxHyb+k] = v, d
		}
	}
}

func (p *psState) mixSlots(lo, hi, nFrom int, den float32) {
	nh, _, _, _ := p.consts()
	for n := lo; n < hi; n++ {
		var t float32
		if den != 0 {
			t = float32(n-nFrom) / den
		}
		psMixRow(p.l[n][:nh], p.r[n][:nh], p.s[n][:nh], p.d[n][:nh], p.hf[:], p.hd[:], t)
	}
}

func psMixRowGo(l, r, s, d, hf, hd []complex64, t float32) {
	n := len(l)
	r, s, d = r[:n], s[:n], d[:n]
	f0, f1, f2, f3 := hf[:n], hf[psMaxHyb:psMaxHyb+n], hf[2*psMaxHyb:2*psMaxHyb+n], hf[3*psMaxHyb:3*psMaxHyb+n]
	d0, d1, d2, d3 := hd[:n], hd[psMaxHyb:psMaxHyb+n], hd[2*psMaxHyb:2*psMaxHyb+n], hd[3*psMaxHyb:3*psMaxHyb+n]
	for k := range l {
		h0, h1 := f0[k]+scale(d0[k], t), f1[k]+scale(d1[k], t)
		h2, h3 := f2[k]+scale(d2[k], t), f3[k]+scale(d3[k], t)
		l[k] = cmul(h0, s[k]) + cmul(h2, d[k])
		r[k] = cmul(h1, s[k]) + cmul(h3, d[k])
	}
}

func conjBand(is34 bool, k int) bool {
	if is34 {
		return k >= 9 && k <= 11
	}

	return k <= 1
}

func (p *psState) hybridSynthesis(lf int, left, right [][64]complex64) {
	h := &p.hyb
	spans := [][2]int{{0, 6}, {6, 8}, {8, 10}}
	if p.is34 {
		spans = [][2]int{{0, 12}, {12, 20}, {20, 24}, {24, 28}, {28, 32}}
	}

	for n := range lf {
		for side, dst := range [][][64]complex64{left, right} {
			src := &p.l[n]
			if side == 1 {
				src = &p.r[n]
			}
			out := &dst[n]
			*out = [64]complex64{}
			for b, sp := range spans {
				for k := sp[0]; k < sp[1]; k++ {
					out[b] += src[k]
				}
			}
			for k := h.split; k < 64; k++ {
				out[k] = src[h.off+k-h.split]
			}
		}
	}
}
