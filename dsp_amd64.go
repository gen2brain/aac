//go:build amd64 && !noasm

package aac

var hasAVX2 = cpuidAVX2()

func cpuidAVX2() bool

//go:noescape
func fft4FirstSSE(xr, xi, yr, yi, w *float32, m int)

//go:noescape
func fft4SSE(xr, xi, yr, yi, w *float32, s, m int)

//go:noescape
func fft4AVX2(xr, xi, yr, yi, w *float32, s, m int)

//go:noescape
func fft2AVX2(xr, xi, yr, yi *float32, s int)

//go:noescape
func qmfAnaWindowAVX2(u, x, w *float32)

//go:noescape
func qmfSynWindowAVX2(out, v, w *float32)

//go:noescape
func sbrHFRowAVX2(dst, x0, x1, x2, a0, a1 *complex64, n int)

//go:noescape
func sbrGainRowAVX2(dst, x *complex64, gain, nq *float32, noise *complex64, n int)

//go:noescape
func psAllpassRowAVX2(d, x, in2, w0, w1, w2, c *complex64, a, r *float32, n int)

//go:noescape
func psHybridFIRAVX2(out, buf, flt *complex64, n int)

//go:noescape
func psMixRowAVX2(l, r, s, d, hf, hd *complex64, t float32, n int)

//go:noescape
func qmfAnaPreAVX2(re, im, u, tw *float32)

//go:noescape
func qmfAnaPostAVX2(out *complex64, or, oi, tw *float32)

//go:noescape
func qmfSynPreAVX2(re, im *float32, x *complex64)

//go:noescape
func qmfSynPostAVX2(v, c, s *float32)

//go:noescape
func sbrCovAVX2(cov *float64, x *complex64, n, lf int)

//go:noescape
func sbrSmoothRowAVX2(dst, r0, r1, r2, r3, r4, h *float32, n int)

//go:noescape
func winAddAVX2(d, a, s, w *float32, n int)

//go:noescape
func winSubAVX2(d, a, s, w *float32, n int)

//go:noescape
func winSubRevAVX2(d, a, s, w *float32, n int)

//go:noescape
func interleave2AVX2(dst, a, b *float32, n int)

//go:noescape
func fft32AVX2(xr, xi, yr, yi, tw *float32)

//go:noescape
func dct4PreAVX2(re, im, in, tr, ti *float32, m int)

//go:noescape
func dct4PostAVX2(u, re, im, tr, ti *float32, m int)

func dspInit() {
	fftRadix4 = func(xr, xi, yr, yi, w []float32, s, m int) {
		n := 4 * s * m
		xr, xi, yr, yi, w = xr[:n], xi[:n], yr[:n], yi[:n], w[:6*m]
		switch {
		case s == 1 && m%4 == 0:
			fft4FirstSSE(&xr[0], &xi[0], &yr[0], &yi[0], &w[0], m)
		case s == 4:
			fft4SSE(&xr[0], &xi[0], &yr[0], &yi[0], &w[0], s, m)
		case s%8 == 0 && hasAVX2:
			fft4AVX2(&xr[0], &xi[0], &yr[0], &yi[0], &w[0], s, m)
		default:
			fftRadix4Go(xr, xi, yr, yi, w, s, m)
		}
	}

	if !hasAVX2 {
		return
	}

	qmfAnaWindow = func(u *[64]float32, x []float32, w *[320]float32) {
		qmfAnaWindowAVX2(&u[0], &x[:320][0], &w[0])
	}

	qmfAnaPre = func(re, im *[32]float32, u *[64]float32, tw *[6][32]float32) {
		qmfAnaPreAVX2(&re[0], &im[0], &u[0], &tw[0][0])
	}

	qmfAnaPost = func(out *[32]complex64, or, oi *[32]float32, tw *[6][32]float32) {
		qmfAnaPostAVX2(&out[0], &or[0], &oi[0], &tw[0][0])
	}

	qmfSynPre = func(re, im *[64]float32, x *[64]complex64) {
		qmfSynPreAVX2(&re[0], &im[0], &x[0])
	}

	qmfSynPost = func(v *[128]float32, c, s *[64]float32) {
		qmfSynPostAVX2(&v[0], &c[0], &s[0])
	}

	qmfSynWindow = func(out, v []float32) {
		qmfSynWindowAVX2(&out[:64][0], &v[:1280][0], &qmfWindow[0])
	}

	sbrHFRow = func(dst, x0, x1, x2, a0, a1 []complex64) {
		if n := len(dst); n > 0 {
			sbrHFRowAVX2(&dst[0], &x0[:n][0], &x1[:n][0], &x2[:n][0], &a0[:n][0], &a1[:n][0], n)
		}
	}

	sbrCov = func(cov *[8][32]float64, xl *[sbrCols][32]complex64, lo, hi, lf int) {
		n := (hi - lo) &^ 3
		if n > 0 {
			sbrCovAVX2(&cov[0][lo], &xl[0][lo], n, lf)
		}
		if lo+n < hi {
			sbrCovGo(cov, xl, lo+n, hi, lf)
		}
	}

	sbrSmoothRow = func(dst, r0, r1, r2, r3, r4 []float32) {
		n := len(dst) &^ 7
		if n > 0 {
			sbrSmoothRowAVX2(&dst[0], &r0[:n][0], &r1[:n][0], &r2[:n][0], &r3[:n][0], &r4[:n][0], &sbrHSmooth[0], n)
		}
		if n < len(dst) {
			sbrSmoothRowGo(dst[n:], r0[n:], r1[n:], r2[n:], r3[n:], r4[n:])
		}
	}

	sbrGainRow = func(dst, x []complex64, g, q []float32, noise []complex64) {
		if n := len(dst); n > 0 {
			sbrGainRowAVX2(&dst[0], &x[:n][0], &g[:n][0], &q[:n][0], &noise[:n][0], n)
		}
	}

	psAllpassRow = func(d, x, in2, w0, w1, w2, c []complex64, a, r []float32) {
		n := len(d) &^ 3
		if n > 0 {
			psAllpassRowAVX2(&d[0], &x[:n][0], &in2[:n][0], &w0[:n][0], &w1[:n][0], &w2[:n][0], &c[:4*psAllpass34][0], &a[:3*psAllpass34][0], &r[:n][0], n)
		}
		if n < len(d) {
			psAllpassRowGo(d[n:], x[n:], in2[n:], w0[n:], w1[n:], w2[n:], c[n:], a[n:], r[n:])
		}
	}

	psHybridFIR = func(out, buf []complex64, flt *[13]complex64) {
		n := len(out) &^ 3
		if n > 0 {
			psHybridFIRAVX2(&out[0], &buf[:n+12][0], &flt[0], n)
		}
		if n < len(out) {
			psHybridFIRGo(out[n:], buf[n:], flt)
		}
	}

	psMixRow = func(l, r, s, d, hf, hd []complex64, t float32) {
		n := len(l) &^ 3
		if n > 0 {
			psMixRowAVX2(&l[0], &r[:n][0], &s[:n][0], &d[:n][0], &hf[:4*psMaxHyb][0], &hd[:4*psMaxHyb][0], t, n)
		}
		if n < len(l) {
			psMixRowGo(l[n:], r[n:], s[n:], d[n:], hf[n:], hd[n:], t)
		}
	}

	fft32 = func(xr, xi, yr, yi []float32, tw *[12][8]float32) {
		fft32AVX2(&xr[:32][0], &xi[:32][0], &yr[:32][0], &yi[:32][0], &tw[0][0])
	}

	interleave2 = func(dst, a, b []float32) {
		n := len(a) &^ 7
		if n > 0 {
			interleave2AVX2(&dst[:2*n][0], &a[0], &b[:n][0], n)
		}
		if n < len(a) {
			interleave2Go(dst[2*n:], a[n:], b[n:])
		}
	}

	winAdd = func(d, a, s, w []float32) {
		n := len(d) &^ 3
		if n > 0 {
			winAddAVX2(&d[0], &a[:n][0], &s[:n][0], &w[:n][0], n)
		}
		if n < len(d) {
			winAddGo(d[n:], a[n:], s[n:], w[n:])
		}
	}

	winSub = func(d, a, s, w []float32) {
		n := len(d) &^ 3
		if n > 0 {
			winSubAVX2(&d[0], &a[:n][0], &s[:n][0], &w[:n][0], n)
		}
		if n < len(d) {
			winSubGo(d[n:], a[n:], s[n:], w[n:])
		}
	}

	winSubRev = func(d, a, s, w []float32) {
		n, m := len(d)&^3, len(d)
		if n > 0 {
			winSubRevAVX2(&d[0], &a[:n][0], &s[m-n : m][0], &w[:n][0], n)
		}
		if n < m {
			winSubRevGo(d[n:], a[n:], s[:m-n], w[n:])
		}
	}

	dct4Pre = func(re, im, in, tr, ti []float32) {
		h := len(in) / 2
		re, im, tr, ti = re[:h], im[:h], tr[:h], ti[:h]
		if len(in)%32 == 0 {
			dct4PreAVX2(&re[0], &im[0], &in[0], &tr[0], &ti[0], len(in))
		} else {
			dct4PreGo(re, im, in, tr, ti)
		}
	}

	dct4Post = func(u, re, im, tr, ti []float32) {
		h := len(u) / 2
		re, im, tr, ti = re[:h], im[:h], tr[:h], ti[:h]
		if len(u)%32 == 0 {
			dct4PostAVX2(&u[0], &re[0], &im[0], &tr[0], &ti[0], len(u))
		} else {
			dct4PostGo(u, re, im, tr, ti)
		}
	}

	fftRadix2 = func(xr, xi, yr, yi, w []float32, s, m int) {
		n := 2 * s * m
		xr, xi, yr, yi, w = xr[:n], xi[:n], yr[:n], yi[:n], w[:2*m]
		if m == 1 && s%8 == 0 {
			fft2AVX2(&xr[0], &xi[0], &yr[0], &yi[0], s)
		} else {
			fftRadix2Go(xr, xi, yr, yi, w, s, m)
		}
	}
}
