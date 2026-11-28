//go:build arm64 && go1.27 && !noasm

package aac

//go:noescape
func fft4FirstNEON(xr, xi, yr, yi, w *float32, m int)

//go:noescape
func fft4NEON(xr, xi, yr, yi, w *float32, s, m int)

//go:noescape
func fft2NEON(xr, xi, yr, yi *float32, s int)

//go:noescape
func dct4PreNEON(re, im, in, tr, ti *float32, m int)

//go:noescape
func dct4PostNEON(u, re, im, tr, ti *float32, m int)

//go:noescape
func qmfAnaWindowNEON(u, x, w *float32)

//go:noescape
func qmfSynWindowNEON(out, v, w *float32)

//go:noescape
func sbrHFRowNEON(dst, x0, x1, x2, a0, a1 *complex64, n int)

//go:noescape
func sbrGainRowNEON(dst, x *complex64, gain, nq *float32, noise *complex64, n int)

//go:noescape
func psAllpassRowNEON(d, x, in2, w0, w1, w2, c *complex64, a, r *float32, n int)

//go:noescape
func psHybridFIRNEON(out, buf, flt *complex64, n int)

//go:noescape
func psMixRowNEON(l, r, s, d, hf, hd *complex64, t float32, n int)

//go:noescape
func qmfAnaPreNEON(re, im, u, tw *float32)

//go:noescape
func qmfAnaPostNEON(out *complex64, or, oi, tw *float32)

//go:noescape
func qmfSynPreNEON(re, im *float32, x *complex64)

//go:noescape
func qmfSynPostNEON(v, c, s *float32)

//go:noescape
func sbrCovNEON(cov *float64, x *complex64, n, lf int)

//go:noescape
func sbrSmoothRowNEON(dst, r0, r1, r2, r3, r4, h *float32, n int)

//go:noescape
func winAddNEON(d, a, s, w *float32, n int)

//go:noescape
func winSubNEON(d, a, s, w *float32, n int)

//go:noescape
func winSubRevNEON(d, a, s, w *float32, n int)

//go:noescape
func interleave2NEON(dst, a, b *float32, n int)

//go:noescape
func fft32NEON(xr, xi, yr, yi, tw *float32)

func dspInit() {
	fftRadix4 = func(xr, xi, yr, yi, w []float32, s, m int) {
		n := 4 * s * m
		xr, xi, yr, yi, w = xr[:n], xi[:n], yr[:n], yi[:n], w[:6*m]
		switch {
		case s == 1 && m%4 == 0:
			fft4FirstNEON(&xr[0], &xi[0], &yr[0], &yi[0], &w[0], m)
		case s%4 == 0:
			fft4NEON(&xr[0], &xi[0], &yr[0], &yi[0], &w[0], s, m)
		default:
			fftRadix4Go(xr, xi, yr, yi, w, s, m)
		}
	}

	fftRadix2 = func(xr, xi, yr, yi, w []float32, s, m int) {
		n := 2 * s * m
		xr, xi, yr, yi, w = xr[:n], xi[:n], yr[:n], yi[:n], w[:2*m]
		if m == 1 && s%4 == 0 {
			fft2NEON(&xr[0], &xi[0], &yr[0], &yi[0], s)
		} else {
			fftRadix2Go(xr, xi, yr, yi, w, s, m)
		}
	}

	dct4Pre = func(re, im, in, tr, ti []float32) {
		h := len(in) / 2
		re, im, tr, ti = re[:h], im[:h], tr[:h], ti[:h]
		if len(in)%16 == 0 {
			dct4PreNEON(&re[0], &im[0], &in[0], &tr[0], &ti[0], len(in))
		} else {
			dct4PreGo(re, im, in, tr, ti)
		}
	}

	dct4Post = func(u, re, im, tr, ti []float32) {
		h := len(u) / 2
		re, im, tr, ti = re[:h], im[:h], tr[:h], ti[:h]
		if len(u)%16 == 0 {
			dct4PostNEON(&u[0], &re[0], &im[0], &tr[0], &ti[0], len(u))
		} else {
			dct4PostGo(u, re, im, tr, ti)
		}
	}

	qmfAnaWindow = func(u *[64]float32, x []float32, w *[320]float32) {
		qmfAnaWindowNEON(&u[0], &x[:320][0], &w[0])
	}

	qmfSynWindow = func(out, v []float32) {
		qmfSynWindowNEON(&out[:64][0], &v[:1280][0], &qmfWindow[0])
	}

	sbrHFRow = func(dst, x0, x1, x2, a0, a1 []complex64) {
		n := len(dst) &^ 3
		if n > 0 {
			sbrHFRowNEON(&dst[0], &x0[:n][0], &x1[:n][0], &x2[:n][0], &a0[:n][0], &a1[:n][0], n)
		}
		if n < len(dst) {
			sbrHFRowGo(dst[n:], x0[n:], x1[n:], x2[n:], a0[n:], a1[n:])
		}
	}

	sbrGainRow = func(dst, x []complex64, g, q []float32, noise []complex64) {
		n := len(dst) &^ 3
		if n > 0 {
			sbrGainRowNEON(&dst[0], &x[:n][0], &g[:n][0], &q[:n][0], &noise[:n][0], n)
		}
		if n < len(dst) {
			sbrGainRowGo(dst[n:], x[n:], g[n:], q[n:], noise[n:])
		}
	}

	psAllpassRow = func(d, x, in2, w0, w1, w2, c []complex64, a, r []float32) {
		n := len(d) &^ 3
		if n > 0 {
			psAllpassRowNEON(&d[0], &x[:n][0], &in2[:n][0], &w0[:n][0], &w1[:n][0], &w2[:n][0], &c[:4*psAllpass34][0], &a[:3*psAllpass34][0], &r[:n][0], n)
		}
		if n < len(d) {
			psAllpassRowGo(d[n:], x[n:], in2[n:], w0[n:], w1[n:], w2[n:], c[n:], a[n:], r[n:])
		}
	}

	psHybridFIR = func(out, buf []complex64, flt *[13]complex64) {
		n := len(out) &^ 3
		if n > 0 {
			psHybridFIRNEON(&out[0], &buf[:n+12][0], &flt[0], n)
		}
		if n < len(out) {
			psHybridFIRGo(out[n:], buf[n:], flt)
		}
	}

	psMixRow = func(l, r, s, d, hf, hd []complex64, t float32) {
		n := len(l) &^ 3
		if n > 0 {
			psMixRowNEON(&l[0], &r[:n][0], &s[:n][0], &d[:n][0], &hf[:4*psMaxHyb][0], &hd[:4*psMaxHyb][0], t, n)
		}
		if n < len(l) {
			psMixRowGo(l[n:], r[n:], s[n:], d[n:], hf[n:], hd[n:], t)
		}
	}

	qmfAnaPre = func(re, im *[32]float32, u *[64]float32, tw *[6][32]float32) {
		qmfAnaPreNEON(&re[0], &im[0], &u[0], &tw[0][0])
	}

	qmfAnaPost = func(out *[32]complex64, or, oi *[32]float32, tw *[6][32]float32) {
		qmfAnaPostNEON(&out[0], &or[0], &oi[0], &tw[0][0])
	}

	qmfSynPre = func(re, im *[64]float32, x *[64]complex64) {
		qmfSynPreNEON(&re[0], &im[0], &x[0])
	}

	qmfSynPost = func(v *[128]float32, c, s *[64]float32) {
		qmfSynPostNEON(&v[0], &c[0], &s[0])
	}

	sbrCov = func(cov *[8][32]float64, xl *[sbrCols][32]complex64, lo, hi, lf int) {
		n := (hi - lo) &^ 1
		if n > 0 {
			sbrCovNEON(&cov[0][lo], &xl[0][lo], n, lf)
		}
		if lo+n < hi {
			sbrCovGo(cov, xl, lo+n, hi, lf)
		}
	}

	sbrSmoothRow = func(dst, r0, r1, r2, r3, r4 []float32) {
		n := len(dst) &^ 3
		if n > 0 {
			sbrSmoothRowNEON(&dst[0], &r0[:n][0], &r1[:n][0], &r2[:n][0], &r3[:n][0], &r4[:n][0], &sbrHSmooth[0], n)
		}
		if n < len(dst) {
			sbrSmoothRowGo(dst[n:], r0[n:], r1[n:], r2[n:], r3[n:], r4[n:])
		}
	}

	winAdd = func(d, a, s, w []float32) {
		n := len(d) &^ 3
		if n > 0 {
			winAddNEON(&d[0], &a[:n][0], &s[:n][0], &w[:n][0], n)
		}
		if n < len(d) {
			winAddGo(d[n:], a[n:], s[n:], w[n:])
		}
	}

	winSub = func(d, a, s, w []float32) {
		n := len(d) &^ 3
		if n > 0 {
			winSubNEON(&d[0], &a[:n][0], &s[:n][0], &w[:n][0], n)
		}
		if n < len(d) {
			winSubGo(d[n:], a[n:], s[n:], w[n:])
		}
	}

	winSubRev = func(d, a, s, w []float32) {
		n, m := len(d)&^3, len(d)
		if n > 0 {
			winSubRevNEON(&d[0], &a[:n][0], &s[m-n : m][0], &w[:n][0], n)
		}
		if n < m {
			winSubRevGo(d[n:], a[n:], s[:m-n], w[n:])
		}
	}

	interleave2 = func(dst, a, b []float32) {
		n := len(a) &^ 3
		if n > 0 {
			interleave2NEON(&dst[:2*n][0], &a[0], &b[:n][0], n)
		}
		if n < len(a) {
			interleave2Go(dst[2*n:], a[n:], b[n:])
		}
	}

	fft32 = func(xr, xi, yr, yi []float32, tw *[12][8]float32) {
		fft32NEON(&xr[:32][0], &xi[:32][0], &yr[:32][0], &yi[:32][0], &tw[0][0])
	}
}
