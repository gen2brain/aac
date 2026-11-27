package aac

import (
	"math"
	"math/bits"
)

type fft struct {
	n   int
	rev []uint16
	tw  []float32
}

func newFFT(n int) *fft {
	f := &fft{n: n, rev: make([]uint16, n)}

	lg := bits.TrailingZeros(uint(n))
	for i := range n {
		f.rev[i] = uint16(bits.Reverse16(uint16(i)) >> (16 - lg))
	}

	for size := 8; size <= n; size <<= 1 {
		for k := range size / 2 {
			s, c := math.Sincos(2 * math.Pi * float64(k) / float64(size))
			f.tw = append(f.tw, float32(c), float32(s))
		}
	}

	return f
}

func (f *fft) inverse(re, im []float32) {
	n := f.n
	re, im = re[:n], im[:n]

	for i := 0; i < n; i += 4 {
		r0, i0 := re[i]+re[i+1], im[i]+im[i+1]
		r1, i1 := re[i]-re[i+1], im[i]-im[i+1]
		r2, i2 := re[i+2]+re[i+3], im[i+2]+im[i+3]
		r3, i3 := re[i+2]-re[i+3], im[i+2]-im[i+3]
		re[i], im[i] = r0+r2, i0+i2
		re[i+2], im[i+2] = r0-r2, i0-i2
		re[i+1], im[i+1] = r1-i3, i1+r3
		re[i+3], im[i+3] = r1+i3, i1-r3
	}

	tw := f.tw
	for size := 8; size <= n; size <<= 1 {
		half := size >> 1
		w := tw[:size]
		tw = tw[size:]

		for start := 0; start < n; start += size {
			ar, ai := re[start:start+half], im[start:start+half]
			br, bi := re[start+half:start+size], im[start+half:start+size]
			for k := range half {
				wr, wi := w[2*k], w[2*k+1]
				tr := br[k]*wr - bi[k]*wi
				ti := br[k]*wi + bi[k]*wr
				br[k], bi[k] = ar[k]-tr, ai[k]-ti
				ar[k], ai[k] = ar[k]+tr, ai[k]+ti
			}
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
	dft    map[int][]complex64
	x, y   []complex64
}

func newMixedFFT(n int) *mixedFFT {
	f := &mixedFFT{n: n, dft: map[int][]complex64{}, x: make([]complex64, n), y: make([]complex64, n)}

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

		if f.dft[r] == nil {
			w := make([]complex64, r*r)
			for t := range r {
				for k := range r {
					sn, cs := math.Sincos(2 * math.Pi * float64(t*k%r) / float64(r))
					w[t*r+k] = complex(float32(cs), float32(sn))
				}
			}
			f.dft[r] = w
		}

		cur, s = m, s*r
	}

	return f
}

func (f *mixedFFT) inverse(re, im []float32) {
	x, y := f.x, f.y
	for i := range f.n {
		x[i] = complex(re[i], im[i])
	}

	var c [5]complex64
	for _, st := range f.stages {
		r, s, m := st.radix, st.s, st.n/st.radix
		w := f.dft[r]
		for p := range m {
			for q := range s {
				for k := range r {
					c[k] = x[q+s*(p+k*m)]
				}
				for t := range r {
					var v complex64
					for k := range r {
						v += c[k] * w[t*r+k]
					}
					y[q+s*(r*p+t)] = v * st.tw[p*r+t]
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

func (t *imdct) transform(out, in []float32) {
	m := t.m
	h := m / 2
	re, im, u := t.re[:h], t.im[:h], t.u[:m]
	in, out = in[:m], out[:2*m]
	if t.mixed != nil {
		for p := range h {
			a, b := in[2*p], -in[m-1-2*p]
			c, s := t.tr[p], t.ti[p]
			re[p] = a*c - b*s
			im[p] = a*s + b*c
		}

		t.mixed.inverse(re, im)
	} else {
		rev := t.fft.rev[:h]
		for p := range h {
			a, b := in[2*p], -in[m-1-2*p]
			c, s := t.tr[p], t.ti[p]
			j := rev[p]
			re[j] = a*c - b*s
			im[j] = a*s + b*c
		}

		t.fft.inverse(re, im)
	}

	for q := range h {
		c, s := t.tr[q], t.ti[q]
		u[2*q] = re[q]*c - im[q]*s
		u[m-1-2*q] = re[q]*s + im[q]*c
	}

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
