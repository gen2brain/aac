package aac

import (
	"math"
	"slices"
	"sync"
)

const (
	sbrFixFix = iota
	sbrFixVar
	sbrVarFix
	sbrVarVar
)

const (
	sbrMaxEnv   = 5
	sbrMaxNoise = 5
	sbrMaxBands = 64
	sbrHFAdj    = 2
	sbrHFGen    = 8
	sbrMaxSlots = 32
	sbrMaxPatch = 6
	sbrExtPS    = 2
)

type sbrHeader struct {
	ampRes        bool
	startFreq     int
	stopFreq      int
	xoverBand     int
	freqScale     int
	alterScale    bool
	noiseBands    int
	limiterBands  int
	limiterGains  int
	interpolFreq  bool
	smoothingMode bool
}

func (h *sbrHeader) geometry(o *sbrHeader) bool {
	return h.startFreq != o.startFreq || h.stopFreq != o.stopFreq || h.xoverBand != o.xoverBand ||
		h.freqScale != o.freqScale || h.alterScale != o.alterScale || h.noiseBands != o.noiseBands
}

type sbrGrid struct {
	class    int
	numEnv   int
	numNoise int
	freqRes  [sbrMaxEnv]bool
	bord0    int
	bord1    int
	rel0     [4]int
	rel1     [4]int
	nRel0    int
	nRel1    int
	pointer  int
	ampRes   bool
	tE       [sbrMaxEnv + 1]int
	tQ       [3]int
	lA       int
}

type sbrFrame struct {
	grid        sbrGrid
	dfEnv       [sbrMaxEnv]bool
	dfNoise     [2]bool
	invf        [sbrMaxNoise]int
	env         [sbrMaxEnv][sbrMaxBands]int
	noise       [2][sbrMaxNoise]int
	addHarmonic [sbrMaxBands]bool
	harmonic    bool
}

type sbrTables struct {
	k0, k2 int
	kx, m  int
	master []int
	high   []int
	low    []int
	noise  []int
	lim    []int
	nHigh  int
	nLow   int
	nQ     int
	pStart []int
	pNum   []int
	bandHi [sbrMaxBands]int
	bandLo [sbrMaxBands]int
	bandQ  [sbrMaxBands]int
	hiToLo [sbrMaxBands]int
	loToHi [sbrMaxBands]int
}

var (
	sbrHuffOnce   sync.Once
	sbrHuffTables [10]huffTable
)

const (
	tEnv15 = iota
	fEnv15
	tEnvBal15
	fEnvBal15
	tEnv30
	fEnv30
	tEnvBal30
	fEnvBal30
	tNoise30
	tNoiseBal30
)

var sbrLav = [10]int{60, 60, 24, 24, 31, 31, 12, 12, 31, 12}

func initSBRHuff() {
	sbrHuffOnce.Do(func() {
		for i, cb := range sbrCodebooks {
			sbrHuffTables[i] = buildHuff(cb.lens, cb.codes)
		}
	})
}

func (b *bitReader) sbrHuff(t int) (int, bool) {
	v, ok := b.huff(&sbrHuffTables[t])

	return v - sbrLav[t], ok
}

func readSBRHeader(br *bitReader) sbrHeader {
	h := sbrHeader{
		freqScale:     2,
		alterScale:    true,
		noiseBands:    2,
		limiterBands:  2,
		limiterGains:  2,
		interpolFreq:  true,
		smoothingMode: true,
	}

	h.ampRes = br.bit()
	h.startFreq = int(br.read(4))
	h.stopFreq = int(br.read(4))
	h.xoverBand = int(br.read(3))
	br.read(2)
	extra1, extra2 := br.bit(), br.bit()
	if extra1 {
		h.freqScale = int(br.read(2))
		h.alterScale = br.bit()
		h.noiseBands = int(br.read(2))
	}
	if extra2 {
		h.limiterBands = int(br.read(2))
		h.limiterGains = int(br.read(2))
		h.interpolFreq = br.bit()
		h.smoothingMode = br.bit()
	}

	return h
}

func ceilLog2(n int) uint {
	b := uint(0)
	for 1<<b < n {
		b++
	}

	return b
}

func readSBRGrid(br *bitReader, g *sbrGrid, ampRes bool) error {
	*g = sbrGrid{class: int(br.read(2)), ampRes: ampRes}

	switch g.class {
	case sbrFixFix:
		g.numEnv = 1 << br.read(2)
		if g.numEnv > sbrMaxEnv {
			return ErrInvalid
		}
		if g.numEnv == 1 {
			g.ampRes = false
		}
		r := br.bit()
		for i := range g.numEnv {
			g.freqRes[i] = r
		}

	case sbrFixVar:
		g.bord1 = int(br.read(2))
		g.nRel1 = int(br.read(2))
		g.numEnv = g.nRel1 + 1
		for i := range g.nRel1 {
			g.rel1[i] = 2*int(br.read(2)) + 2
		}
		g.pointer = int(br.read(ceilLog2(g.numEnv + 1)))
		for i := range g.numEnv {
			g.freqRes[g.numEnv-1-i] = br.bit()
		}

	case sbrVarFix:
		g.bord0 = int(br.read(2))
		g.nRel0 = int(br.read(2))
		g.numEnv = g.nRel0 + 1
		for i := range g.nRel0 {
			g.rel0[i] = 2*int(br.read(2)) + 2
		}
		g.pointer = int(br.read(ceilLog2(g.numEnv + 1)))
		for i := range g.numEnv {
			g.freqRes[i] = br.bit()
		}

	case sbrVarVar:
		g.bord0 = int(br.read(2))
		g.bord1 = int(br.read(2))
		g.nRel0 = int(br.read(2))
		g.nRel1 = int(br.read(2))
		g.numEnv = g.nRel0 + g.nRel1 + 1
		if g.numEnv > sbrMaxEnv {
			return ErrInvalid
		}
		for i := range g.nRel0 {
			g.rel0[i] = 2*int(br.read(2)) + 2
		}
		for i := range g.nRel1 {
			g.rel1[i] = 2*int(br.read(2)) + 2
		}
		g.pointer = int(br.read(ceilLog2(g.numEnv + 1)))
		for i := range g.numEnv {
			g.freqRes[i] = br.bit()
		}
	}

	g.numNoise = 1
	if g.numEnv > 1 {
		g.numNoise = 2
	}

	return nil
}

func (g *sbrGrid) times(slots int) error {
	le := g.numEnv

	lead, trail := 0, slots
	if g.class == sbrVarFix || g.class == sbrVarVar {
		lead = g.bord0
	}
	if g.class == sbrFixVar || g.class == sbrVarVar {
		trail = g.bord1 + slots
	}

	g.tE[0], g.tE[le] = lead, trail
	switch g.class {
	case sbrFixFix:
		step := (2*slots + le) / (2 * le)
		for l := 1; l < le; l++ {
			g.tE[l] = lead + l*step
		}
	default:
		for l := 1; l <= g.nRel0; l++ {
			g.tE[l] = g.tE[l-1] + g.rel0[l-1]
		}
		for i := 0; i < g.nRel1; i++ {
			g.tE[le-1-i] = g.tE[le-i] - g.rel1[i]
		}
	}

	for l := range le {
		if g.tE[l+1] <= g.tE[l] {
			return ErrInvalid
		}
	}
	if g.tE[le] > slots+8 {
		return ErrInvalid
	}

	g.tQ[0] = g.tE[0]
	if le == 1 {
		g.tQ[1] = g.tE[1]
	} else {
		mid := 0
		switch g.class {
		case sbrFixFix:
			mid = le / 2
		case sbrVarFix:
			switch g.pointer {
			case 0:
				mid = 1
			case 1:
				mid = le - 1
			default:
				mid = g.pointer - 1
			}
		default:
			if g.pointer <= 1 {
				mid = le - 1
			} else {
				mid = le + 1 - g.pointer
			}
		}
		if mid <= 0 || mid >= le {
			return ErrInvalid
		}
		g.tQ[1], g.tQ[2] = g.tE[mid], g.tE[le]
	}

	g.lA = -1
	switch g.class {
	case sbrFixVar, sbrVarVar:
		if g.pointer > 0 {
			g.lA = le + 1 - g.pointer
		}
	case sbrVarFix:
		if g.pointer > 1 {
			g.lA = g.pointer - 1
		}
	}

	return nil
}

func readSBREnvelope(br *bitReader, f *sbrFrame, t *sbrTables, coupling, second bool) error {
	g := &f.grid
	bal := coupling && second

	var tt, ft, bits uint
	switch {
	case bal && g.ampRes:
		tt, ft, bits = tEnvBal30, fEnvBal30, 5
	case bal:
		tt, ft, bits = tEnvBal15, fEnvBal15, 6
	case g.ampRes:
		tt, ft, bits = tEnv30, fEnv30, 6
	default:
		tt, ft, bits = tEnv15, fEnv15, 7
	}

	for l := range g.numEnv {
		n := t.nLow
		if g.freqRes[l] {
			n = t.nHigh
		}

		k := 0
		if !f.dfEnv[l] {
			f.env[l][0] = int(br.read(bits))
			k = 1
		}
		for ; k < n; k++ {
			tab := ft
			if f.dfEnv[l] {
				tab = tt
			}
			v, ok := br.sbrHuff(int(tab))
			if !ok {
				return ErrInvalid
			}
			f.env[l][k] = v
		}
	}

	return nil
}

func readSBRNoise(br *bitReader, f *sbrFrame, t *sbrTables, coupling, second bool) error {
	tt, ft := uint(tNoise30), uint(fEnv30)
	if coupling && second {
		tt, ft = tNoiseBal30, fEnvBal30
	}

	for l := range f.grid.numNoise {
		k := 0
		if !f.dfNoise[l] {
			f.noise[l][0] = int(br.read(5))
			k = 1
		}
		for ; k < t.nQ; k++ {
			tab := ft
			if f.dfNoise[l] {
				tab = tt
			}
			v, ok := br.sbrHuff(int(tab))
			if !ok {
				return ErrInvalid
			}
			f.noise[l][k] = v
		}
	}

	return nil
}

func readSBRDtdf(br *bitReader, f *sbrFrame) {
	for l := range f.grid.numEnv {
		f.dfEnv[l] = br.bit()
	}
	for l := range f.grid.numNoise {
		f.dfNoise[l] = br.bit()
	}
}

func readSBRInvf(br *bitReader, f *sbrFrame, t *sbrTables) {
	for i := range t.nQ {
		f.invf[i] = int(br.read(2))
	}
}

func readSBRHarmonic(br *bitReader, f *sbrFrame, t *sbrTables) {
	f.harmonic = br.bit()
	if f.harmonic {
		for i := range t.nHigh {
			f.addHarmonic[i] = br.bit()
		}
	} else {
		clear(f.addHarmonic[:])
	}
}

func nint(x float64) int {
	return int(math.Floor(x + 0.5))
}

var sbrStartOffset = map[int][16]int{
	16000: {-8, -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7},
	22050: {-5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 13},
	24000: {-5, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 16},
	32000: {-6, -4, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 16},
	44100: {-4, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 16, 20},
	64000: {-2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 9, 11, 13, 16, 20, 24},
}

func sbrOffsets(fs int) ([16]int, bool) {
	switch fs {
	case 16000, 22050, 24000, 32000:
		o, ok := sbrStartOffset[fs]
		return o, ok
	case 44100, 48000, 64000:
		return sbrStartOffset[44100], true
	case 88200, 96000:
		return sbrStartOffset[64000], true
	}

	return [16]int{}, false
}

func sbrMin(fs int, a, b, c float64) int {
	v := c
	switch {
	case fs < 32000:
		v = a
	case fs < 64000:
		v = b
	}

	return nint(v * 128 / float64(fs))
}

func warpedBands(lo, hi int, bands, warp float64) []int {
	ratio := float64(hi) / float64(lo)
	n := 2 * nint(bands*math.Log(ratio)/(2*math.Ln2*warp))
	if n <= 0 {
		return nil
	}

	dk := make([]int, n)
	for k := range n {
		dk[k] = nint(float64(lo)*math.Pow(ratio, float64(k+1)/float64(n))) - nint(float64(lo)*math.Pow(ratio, float64(k)/float64(n)))
	}

	return dk
}

func cumulate(start int, dk []int) []int {
	v := make([]int, len(dk)+1)
	v[0] = start
	for i, d := range dk {
		v[i+1] = v[i] + d
	}

	return v
}

func newSBRTables(fs int, h *sbrHeader) (*sbrTables, error) {
	off, ok := sbrOffsets(fs)
	if !ok {
		return nil, ErrUnsupported
	}

	t := &sbrTables{}
	t.k0 = sbrMin(fs, 3000, 4000, 5000) + off[h.startFreq]

	switch h.stopFreq {
	case 14:
		t.k2 = min(2*t.k0, 64)
	case 15:
		t.k2 = min(3*t.k0, 64)
	default:
		sm := sbrMin(fs, 6000, 8000, 10000)
		ratio := 64 / float64(sm)
		var dk [13]int
		for p := range dk {
			dk[p] = nint(float64(sm)*math.Pow(ratio, float64(p+1)/13)) - nint(float64(sm)*math.Pow(ratio, float64(p)/13))
		}
		slices.Sort(dk[:])
		t.k2 = sm
		for _, d := range dk[:h.stopFreq] {
			t.k2 += d
		}
		t.k2 = min(t.k2, 64)
	}

	maxBands := 32
	switch {
	case fs <= 32000:
		maxBands = 48
	case fs <= 44100:
		maxBands = 35
	}
	if t.k2 <= t.k0 || t.k2-t.k0 > maxBands {
		return nil, ErrInvalid
	}

	if h.freqScale == 0 {
		dk, n := 1, 2*((t.k2-t.k0)/2)
		if h.alterScale {
			dk, n = 2, 2*nint(float64(t.k2-t.k0)/4)
		}
		if n <= 0 {
			return nil, ErrInvalid
		}

		v := make([]int, n)
		for i := range v {
			v[i] = dk
		}
		diff := t.k2 - (t.k0 + n*dk)
		for k := n - 1; diff > 0; diff-- {
			v[k]++
			k--
		}
		for k := 0; diff < 0; diff++ {
			v[k]--
			k++
		}
		t.master = cumulate(t.k0, v)
	} else {
		bands := [3]float64{12, 10, 8}[h.freqScale-1]
		warp := 1.0
		if h.alterScale {
			warp = 1.3
		}

		two := float64(t.k2)/float64(t.k0) > 2.2449
		k1 := t.k2
		if two {
			k1 = 2 * t.k0
		}

		dk0 := warpedBands(t.k0, k1, bands, 1)
		if dk0 == nil {
			return nil, ErrInvalid
		}
		slices.Sort(dk0)
		t.master = cumulate(t.k0, dk0)

		if two {
			dk1 := warpedBands(k1, t.k2, bands, warp)
			if dk1 == nil {
				return nil, ErrInvalid
			}
			if mx := slices.Max(dk0); slices.Min(dk1) < mx {
				slices.Sort(dk1)
				change := min(mx-dk1[0], (dk1[len(dk1)-1]-dk1[0])/2)
				dk1[0] += change
				dk1[len(dk1)-1] -= change
			}
			slices.Sort(dk1)
			t.master = append(t.master, cumulate(k1, dk1)[1:]...)
		}
	}

	for i := 1; i < len(t.master); i++ {
		if t.master[i] <= t.master[i-1] {
			return nil, ErrInvalid
		}
	}

	nMaster := len(t.master) - 1
	if h.xoverBand >= nMaster {
		return nil, ErrInvalid
	}

	t.high = t.master[h.xoverBand:]
	t.nHigh = len(t.high) - 1
	t.kx = t.high[0]
	t.m = t.high[t.nHigh] - t.kx
	if t.kx > 32 || t.kx+t.m > 64 || t.m <= 0 {
		return nil, ErrInvalid
	}

	t.nLow = t.nHigh/2 + t.nHigh%2
	t.low = make([]int, t.nLow+1)
	t.low[0] = t.high[0]
	for k := 1; k <= t.nLow; k++ {
		t.low[k] = t.high[2*k-t.nHigh%2]
	}

	t.nQ = 1
	if h.noiseBands > 0 {
		t.nQ = max(1, nint(float64(h.noiseBands)*math.Log2(float64(t.k2)/float64(t.kx))))
	}
	if t.nQ > sbrMaxNoise {
		return nil, ErrInvalid
	}
	t.noise = make([]int, t.nQ+1)
	t.noise[0] = t.low[0]
	prev := 0
	for k := 1; k <= t.nQ; k++ {
		prev += (t.nLow - prev) / (t.nQ + 1 - k)
		t.noise[k] = t.low[prev]
	}

	if err := t.buildPatches(fs); err != nil {
		return nil, err
	}

	t.buildLimiter(h.limiterBands)

	band := func(f []int, out *[sbrMaxBands]int) {
		for k := t.kx; k < t.kx+t.m; k++ {
			for i := range len(f) - 1 {
				if f[i] <= k && k < f[i+1] {
					out[k-t.kx] = i
				}
			}
		}
	}
	band(t.high, &t.bandHi)
	band(t.low, &t.bandLo)
	band(t.noise, &t.bandQ)

	for k := range t.nHigh {
		for i := range t.nLow {
			if t.low[i] <= t.high[k] && t.high[k] < t.low[i+1] {
				t.hiToLo[k] = i
			}
		}
	}
	for k := range t.nLow {
		for i := range t.nHigh + 1 {
			if t.high[i] == t.low[k] {
				t.loToHi[k] = i
			}
		}
	}

	return t, nil
}

func (t *sbrTables) buildPatches(fs int) error {
	nMaster := len(t.master) - 1
	msb, usb := t.k0, t.kx
	goal := nint(2.048e6 / float64(fs))

	k := nMaster
	if goal < t.kx+t.m {
		k = 0
		for i := 0; t.master[i] < goal; i++ {
			k = i + 1
		}
	}

	t.pStart, t.pNum = t.pStart[:0], t.pNum[:0]
	for guard := 0; ; guard++ {
		if guard > 64 {
			return ErrInvalid
		}

		j := k
		sb, odd := 0, 0
		for {
			sb = t.master[j]
			odd = (sb - 2 + t.k0) & 1
			if sb <= t.k0-1+msb-odd {
				break
			}
			if j == 0 {
				return ErrInvalid
			}
			j--
		}

		n := max(sb-usb, 0)
		if n > 0 {
			s := t.k0 - odd - n
			if s < 0 || len(t.pNum) >= sbrMaxPatch {
				return ErrInvalid
			}
			t.pStart = append(t.pStart, s)
			t.pNum = append(t.pNum, n)
			usb = sb
			msb = sb
		} else {
			msb = t.kx
		}

		if t.master[k]-sb < 3 {
			k = nMaster
		}
		if sb == t.kx+t.m {
			break
		}
	}

	if n := len(t.pNum); n > 1 && t.pNum[n-1] < 3 {
		t.pStart, t.pNum = t.pStart[:n-1], t.pNum[:n-1]
	}

	if len(t.pNum) == 0 {
		return ErrInvalid
	}

	return nil
}

func (t *sbrTables) buildLimiter(bands int) {
	if bands == 0 {
		t.lim = []int{t.low[0], t.low[t.nLow]}
		return
	}

	per := [3]float64{1.2, 2, 3}[bands-1]

	borders := []int{t.kx}
	for _, n := range t.pNum {
		borders = append(borders, borders[len(borders)-1]+n)
	}

	lim := slices.Clone(t.low)
	if len(t.pNum) > 1 {
		lim = append(lim, borders[1:len(t.pNum)]...)
	}
	slices.Sort(lim)

	for k := 1; k < len(lim); {
		if math.Log2(float64(lim[k])/float64(lim[k-1]))*per >= 0.49 {
			k++
			continue
		}

		switch {
		case lim[k] == lim[k-1]:
			lim = slices.Delete(lim, k, k+1)
		case !slices.Contains(borders, lim[k]):
			lim = slices.Delete(lim, k, k+1)
		case !slices.Contains(borders, lim[k-1]):
			lim = slices.Delete(lim, k-1, k)
		default:
			k++
		}
	}

	t.lim = lim
}
