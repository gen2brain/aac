package aac

import (
	"math"
	"math/bits"
)

type fftStage struct {
	m int
	w []float32
}

type fft struct {
	n      int
	pos    []uint16
	radix2 []float32
	stages []fftStage
}

func newFFT(n int) *fft {
	f := &fft{n: n, pos: make([]uint16, n)}

	size := n
	if bits.TrailingZeros(uint(n))&1 == 1 {
		f.radix2 = make([]float32, n)
		for j := range n / 2 {
			sn, cs := math.Sincos(2 * math.Pi * float64(j) / float64(n))
			f.radix2[2*j], f.radix2[2*j+1] = float32(cs), float32(sn)
		}
		size = n / 2
	}

	for ; size >= 8; size /= 4 {
		m := size / 4
		st := fftStage{m: m, w: make([]float32, 6*m)}
		for j := range m {
			for q := 1; q <= 3; q++ {
				sn, cs := math.Sincos(2 * math.Pi * float64(j*q) / float64(size))
				st.w[6*j+2*q-2], st.w[6*j+2*q-1] = float32(cs), float32(sn)
			}
		}
		f.stages = append(f.stages, st)
	}

	re, im := make([]float32, n), make([]float32, n)
	re[1] = 1
	f.inverse(re, im)
	for p := range n {
		a := math.Atan2(float64(im[p]), float64(re[p]))
		q := int(math.Round(a*float64(n)/(2*math.Pi))) & (n - 1)
		f.pos[q] = uint16(p)
	}

	return f
}

func (f *fft) inverse(re, im []float32) {
	n := f.n
	re, im = re[:n], im[:n]

	if w := f.radix2; w != nil {
		h := n / 2
		ar, ai, br, bi := re[:h], im[:h], re[h:n], im[h:n]
		w = w[:n]
		for j := range h {
			xr, xi := ar[j]-br[j], ai[j]-bi[j]
			ar[j], ai[j] = ar[j]+br[j], ai[j]+bi[j]
			wr, wi := w[2*j], w[2*j+1]
			br[j], bi[j] = xr*wr-xi*wi, xr*wi+xi*wr
		}
	}

	for _, st := range f.stages {
		m := st.m
		size := 4 * m
		w := st.w[:6*m]
		for s := 0; s < n; s += size {
			r0, i0 := re[s:s+m], im[s:s+m]
			r1, i1 := re[s+m:s+2*m], im[s+m:s+2*m]
			r2, i2 := re[s+2*m:s+3*m], im[s+2*m:s+3*m]
			r3, i3 := re[s+3*m:s+size], im[s+3*m:s+size]
			for j := range m {
				t0r, t0i := r0[j]+r2[j], i0[j]+i2[j]
				t1r, t1i := r0[j]-r2[j], i0[j]-i2[j]
				t2r, t2i := r1[j]+r3[j], i1[j]+i3[j]
				t3r, t3i := i3[j]-i1[j], r1[j]-r3[j]

				r0[j], i0[j] = t0r+t2r, t0i+t2i

				wj := w[6*j : 6*j+6]
				yr, yi := t1r+t3r, t1i+t3i
				r1[j], i1[j] = yr*wj[0]-yi*wj[1], yr*wj[1]+yi*wj[0]
				yr, yi = t0r-t2r, t0i-t2i
				r2[j], i2[j] = yr*wj[2]-yi*wj[3], yr*wj[3]+yi*wj[2]
				yr, yi = t1r-t3r, t1i-t3i
				r3[j], i3[j] = yr*wj[4]-yi*wj[5], yr*wj[5]+yi*wj[4]
			}
		}
	}

	for s := 0; s < n; s += 4 {
		r, i := re[s:s+4], im[s:s+4]
		t0r, t0i := r[0]+r[2], i[0]+i[2]
		t1r, t1i := r[0]-r[2], i[0]-i[2]
		t2r, t2i := r[1]+r[3], i[1]+i[3]
		t3r, t3i := i[3]-i[1], r[1]-r[3]
		r[0], i[0] = t0r+t2r, t0i+t2i
		r[1], i[1] = t1r+t3r, t1i+t3i
		r[2], i[2] = t0r-t2r, t0i-t2i
		r[3], i[3] = t1r-t3r, t1i-t3i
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
	in, u = in[:m], u[:m]
	tr, ti := t.tr[:h], t.ti[:h]

	for p := range h {
		a, b := in[2*p], -in[m-1-2*p]
		c, s := tr[p], ti[p]
		re[p] = a*c - b*s
		im[p] = a*s + b*c
	}

	if t.mixed != nil {
		t.mixed.inverse(re, im)
		for q := range h {
			c, s := tr[q], ti[q]
			u[2*q] = re[q]*c - im[q]*s
			u[m-1-2*q] = re[q]*s + im[q]*c
		}

		return
	}

	t.fft.inverse(re, im)
	pos := t.fft.pos[:h]
	for q := range h {
		c, s := tr[q], ti[q]
		x, y := re[pos[q]], im[pos[q]]
		u[2*q] = x*c - y*s
		u[m-1-2*q] = x*s + y*c
	}
}

func (t *imdct) transform(out, in []float32) {
	m := t.m
	h := m / 2
	u := t.u[:m]
	out = out[:2*m]

	t.dct4(u, in)

	for n := range h {
		out[n] = u[n+h]
	}
	for n := h; n < 3*h; n++ {
		out[n] = -u[3*h-1-n]
	}
	for n := 3 * h; n < 2*m; n++ {
		out[n] = -u[n-3*h]
	}
}
