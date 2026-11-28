package aac

import (
	"math"
)

type fftStage struct {
	radix int
	s     int
	m     int
	w     []float32
}

type fft struct {
	n      int
	stages []fftStage
	re, im []float32
	tw32   *[12][8]float32
}

func newFFT(n int) *fft {
	f := &fft{n: n, re: make([]float32, n), im: make([]float32, n)}

	cur, s := n, 1
	for cur > 1 {
		r := 0
		for _, p := range []int{4, 2, 3, 5} {
			if cur%p == 0 {
				r = p
				break
			}
		}
		if r == 0 {
			panic("aac: unsupported FFT size")
		}

		m := cur / r
		st := fftStage{radix: r, s: s, m: m, w: make([]float32, 2*(r-1)*m)}
		for t := 1; t < r; t++ {
			for p := range m {
				sn, cs := math.Sincos(2 * math.Pi * float64(p*t) / float64(cur))
				st.w[(t-1)*2*m+p], st.w[(t-1)*2*m+m+p] = float32(cs), float32(sn)
			}
		}
		f.stages = append(f.stages, st)

		cur, s = m, s*r
	}

	if n == 32 {
		f.tw32 = new([12][8]float32)
		w0, w1 := f.stages[0].w, f.stages[1].w
		for r := range 6 {
			copy(f.tw32[r][:], w0[8*r:8*r+8])
			for l := range 8 {
				f.tw32[6+r][l] = w1[2*r+l/4]
			}
		}
	}

	return f
}

func (f *fft) inverse(re, im []float32) ([]float32, []float32) {
	if f.tw32 != nil && fft32 != nil {
		fft32(re[:32], im[:32], f.re, f.im, f.tw32)

		return f.re, f.im
	}

	xr, xi := re[:f.n], im[:f.n]
	yr, yi := f.re, f.im

	for _, st := range f.stages {
		switch st.radix {
		case 2:
			fftRadix2(xr, xi, yr, yi, st.w, st.s, st.m)
		case 3:
			fftRadix3Go(xr, xi, yr, yi, st.w, st.s, st.m)
		case 4:
			fftRadix4(xr, xi, yr, yi, st.w, st.s, st.m)
		case 5:
			fftRadix5Go(xr, xi, yr, yi, st.w, st.s, st.m)
		}
		xr, xi, yr, yi = yr, yi, xr, xi
	}

	return xr, xi
}

func fftRadix2Go(xr, xi, yr, yi, w []float32, s, m int) {
	wr, wi := w[:m], w[m:2*m]
	for p := range m {
		c, d := wr[p], wi[p]
		for q := range s {
			i := q + s*p
			ar, ai := xr[i], xi[i]
			br, bi := xr[i+s*m], xi[i+s*m]
			o := q + 2*s*p
			yr[o], yi[o] = ar+br, ai+bi
			tr, ti := ar-br, ai-bi
			yr[o+s], yi[o+s] = tr*c-ti*d, tr*d+ti*c
		}
	}
}

func fftRadix4Go(xr, xi, yr, yi, w []float32, s, m int) {
	w1r, w1i := w[:m], w[m:2*m]
	w2r, w2i := w[2*m:3*m], w[3*m:4*m]
	w3r, w3i := w[4*m:5*m], w[5*m:6*m]
	sm := s * m
	for p := range m {
		for q := range s {
			i := q + s*p
			t0r, t0i := xr[i]+xr[i+2*sm], xi[i]+xi[i+2*sm]
			t1r, t1i := xr[i]-xr[i+2*sm], xi[i]-xi[i+2*sm]
			t2r, t2i := xr[i+sm]+xr[i+3*sm], xi[i+sm]+xi[i+3*sm]
			t3r, t3i := xi[i+3*sm]-xi[i+sm], xr[i+sm]-xr[i+3*sm]

			o := q + 4*s*p
			yr[o], yi[o] = t0r+t2r, t0i+t2i

			vr, vi := t1r+t3r, t1i+t3i
			yr[o+s], yi[o+s] = vr*w1r[p]-vi*w1i[p], vr*w1i[p]+vi*w1r[p]
			vr, vi = t0r-t2r, t0i-t2i
			yr[o+2*s], yi[o+2*s] = vr*w2r[p]-vi*w2i[p], vr*w2i[p]+vi*w2r[p]
			vr, vi = t1r-t3r, t1i-t3i
			yr[o+3*s], yi[o+3*s] = vr*w3r[p]-vi*w3i[p], vr*w3i[p]+vi*w3r[p]
		}
	}
}

func fftRadix3Go(xr, xi, yr, yi, w []float32, s, m int) {
	const s3 = 0.86602540378443864676
	w1r, w1i := w[:m], w[m:2*m]
	w2r, w2i := w[2*m:3*m], w[3*m:4*m]
	sm := s * m
	for p := range m {
		for q := range s {
			i := q + s*p
			ar, ai := xr[i], xi[i]
			sr, si := xr[i+sm]+xr[i+2*sm], xi[i+sm]+xi[i+2*sm]
			dr, di := xr[i+sm]-xr[i+2*sm], xi[i+sm]-xi[i+2*sm]
			tr, ti := ar-sr*0.5, ai-si*0.5
			ur, ui := -di*s3, dr*s3

			o := q + 3*s*p
			yr[o], yi[o] = ar+sr, ai+si
			vr, vi := tr+ur, ti+ui
			yr[o+s], yi[o+s] = vr*w1r[p]-vi*w1i[p], vr*w1i[p]+vi*w1r[p]
			vr, vi = tr-ur, ti-ui
			yr[o+2*s], yi[o+2*s] = vr*w2r[p]-vi*w2i[p], vr*w2i[p]+vi*w2r[p]
		}
	}
}

func fftRadix5Go(xr, xi, yr, yi, w []float32, s, m int) {
	const (
		c1 = 0.30901699437494742410
		c2 = -0.80901699437494742410
		f1 = 0.95105651629515357212
		f2 = 0.58778525229247312917
	)
	sm := s * m
	for p := range m {
		var wr, wi [5]float32
		for t := 1; t < 5; t++ {
			wr[t], wi[t] = w[(t-1)*2*m+p], w[(t-1)*2*m+m+p]
		}
		for q := range s {
			i := q + s*p
			x0r, x0i := xr[i], xi[i]
			a1r, a1i := xr[i+sm]+xr[i+4*sm], xi[i+sm]+xi[i+4*sm]
			b1r, b1i := xr[i+sm]-xr[i+4*sm], xi[i+sm]-xi[i+4*sm]
			a2r, a2i := xr[i+2*sm]+xr[i+3*sm], xi[i+2*sm]+xi[i+3*sm]
			b2r, b2i := xr[i+2*sm]-xr[i+3*sm], xi[i+2*sm]-xi[i+3*sm]
			t1r, t1i := x0r+a1r*c1+a2r*c2, x0i+a1i*c1+a2i*c2
			t2r, t2i := x0r+a1r*c2+a2r*c1, x0i+a1i*c2+a2i*c1
			v1r, v1i := b1r*f1+b2r*f2, b1i*f1+b2i*f2
			v2r, v2i := b1r*f2-b2r*f1, b1i*f2-b2i*f1

			o := q + 5*s*p
			yr[o], yi[o] = x0r+a1r+a2r, x0i+a1i+a2i
			vr, vi := t1r-v1i, t1i+v1r
			yr[o+s], yi[o+s] = vr*wr[1]-vi*wi[1], vr*wi[1]+vi*wr[1]
			vr, vi = t2r-v2i, t2i+v2r
			yr[o+2*s], yi[o+2*s] = vr*wr[2]-vi*wi[2], vr*wi[2]+vi*wr[2]
			vr, vi = t2r+v2i, t2i-v2r
			yr[o+3*s], yi[o+3*s] = vr*wr[3]-vi*wi[3], vr*wi[3]+vi*wr[3]
			vr, vi = t1r+v1i, t1i-v1r
			yr[o+4*s], yi[o+4*s] = vr*wr[4]-vi*wi[4], vr*wi[4]+vi*wr[4]
		}
	}
}

type imdct struct {
	m   int
	fft *fft
	tr  []float32
	ti  []float32
	re  []float32
	im  []float32
	u   []float32
}

func newIMDCT(n int, scale float64) *imdct {
	m := n / 2
	t := &imdct{
		m:  m,
		tr: make([]float32, m/2),
		ti: make([]float32, m/2),
		re: make([]float32, m/2),
		im: make([]float32, m/2),
		u:  make([]float32, m),
	}

	t.fft = newFFT(m / 2)

	s := math.Sqrt(scale)
	for p := range m / 2 {
		sn, cs := math.Sincos(math.Pi * (float64(p) + 0.125) / float64(m))
		t.tr[p], t.ti[p] = float32(cs*s), float32(sn*s)
	}

	return t
}

func (t *imdct) dct4(u, in []float32) {
	m := t.m
	h := m / 2
	re, im := t.re[:h], t.im[:h]
	tr, ti := t.tr[:h], t.ti[:h]

	dct4Pre(re, im, in[:m], tr, ti)

	re, im = t.fft.inverse(re, im)

	dct4Post(u[:m], re, im, tr, ti)
}

func dct4PreGo(re, im, in, tr, ti []float32) {
	m := len(in)
	for p := range len(re) {
		a, b := in[2*p], -in[m-1-2*p]
		c, s := tr[p], ti[p]
		re[p] = a*c - b*s
		im[p] = a*s + b*c
	}
}

func dct4PostGo(u, re, im, tr, ti []float32) {
	m := len(u)
	for q := range len(re) {
		c, s := tr[q], ti[q]
		u[2*q] = re[q]*c - im[q]*s
		u[m-1-2*q] = re[q]*s + im[q]*c
	}
}
