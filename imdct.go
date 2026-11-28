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
		r := 4
		if cur%4 != 0 {
			r = 2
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
		if st.radix == 2 {
			fftRadix2(xr, xi, yr, yi, st.w, st.s, st.m)
		} else {
			fftRadix4(xr, xi, yr, yi, st.w, st.s, st.m)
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

type stage struct {
	radix int
	n     int
	s     int
	tw    []complex64
}

type mixedFFT struct {
	n      int
	stages []stage
	x, y   []complex64
}

func newMixedFFT(n int) *mixedFFT {
	f := &mixedFFT{n: n, x: make([]complex64, n), y: make([]complex64, n)}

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
		st := stage{radix: r, n: cur, s: s, tw: make([]complex64, m*r)}
		for p := range m {
			for t := range r {
				sn, cs := math.Sincos(2 * math.Pi * float64(p*t) / float64(cur))
				st.tw[p*r+t] = complex(float32(cs), float32(sn))
			}
		}
		f.stages = append(f.stages, st)

		cur, s = m, s*r
	}

	return f
}

func (f *mixedFFT) inverse(re, im []float32) {
	x, y := f.x, f.y
	for i := range f.n {
		x[i] = complex(re[i], im[i])
	}

	const (
		s3 = 0.86602540378443864676
		c1 = 0.30901699437494742410
		c2 = -0.80901699437494742410
		f1 = 0.95105651629515357212
		f2 = 0.58778525229247312917
	)

	for _, st := range f.stages {
		r, s, m := st.radix, st.s, st.n/st.radix
		tw := st.tw
		for p := range m {
			w := tw[p*r : p*r+r]
			for q := range s {
				src := q + s*p
				dst := q + s*r*p
				switch r {
				case 2:
					a, b := x[src], x[src+s*m]
					y[dst] = a + b
					y[dst+s] = (a - b) * w[1]
				case 3:
					a, b, c := x[src], x[src+s*m], x[src+2*s*m]
					sum, dif := b+c, b-c
					t := a - sum*0.5
					u := complex(-imag(dif)*s3, real(dif)*s3)
					y[dst] = a + sum
					y[dst+s] = (t + u) * w[1]
					y[dst+2*s] = (t - u) * w[2]
				case 4:
					a, b, c, d := x[src], x[src+s*m], x[src+2*s*m], x[src+3*s*m]
					t0, t1, t2 := a+c, a-c, b+d
					bd := b - d
					t3 := complex(-imag(bd), real(bd))
					y[dst] = t0 + t2
					y[dst+s] = (t1 + t3) * w[1]
					y[dst+2*s] = (t0 - t2) * w[2]
					y[dst+3*s] = (t1 - t3) * w[3]
				case 5:
					x0, x1, x2, x3, x4 := x[src], x[src+s*m], x[src+2*s*m], x[src+3*s*m], x[src+4*s*m]
					a1, b1, a2, b2 := x1+x4, x1-x4, x2+x3, x2-x3
					t1 := x0 + a1*c1 + a2*c2
					t2 := x0 + a1*c2 + a2*c1
					v1 := b1*f1 + b2*f2
					v2 := b1*f2 - b2*f1
					u1 := complex(-imag(v1), real(v1))
					u2 := complex(-imag(v2), real(v2))
					y[dst] = x0 + a1 + a2
					y[dst+s] = (t1 + u1) * w[1]
					y[dst+2*s] = (t2 + u2) * w[2]
					y[dst+3*s] = (t2 - u2) * w[3]
					y[dst+4*s] = (t1 - u1) * w[4]
				}
			}
		}
		x, y = y, x
	}

	for i := range f.n {
		re[i], im[i] = real(x[i]), imag(x[i])
	}
}

type imdct struct {
	m     int
	fft   *fft
	mixed *mixedFFT
	tr    []float32
	ti    []float32
	re    []float32
	im    []float32
	u     []float32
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

	if h := m / 2; h&(h-1) == 0 {
		t.fft = newFFT(h)
	} else {
		t.mixed = newMixedFFT(h)
	}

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

	if t.mixed != nil {
		t.mixed.inverse(re, im)
	} else {
		re, im = t.fft.inverse(re, im)
	}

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
