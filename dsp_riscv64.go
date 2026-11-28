//go:build riscv64 && riscv64.rva23u64 && go1.26 && !noasm

package aac

//go:noescape
func fft4FirstRVV(xr, xi, yr, yi, w *float32, m int)

//go:noescape
func fft4RVV(xr, xi, yr, yi, w *float32, s, m int)

//go:noescape
func fft2RVV(xr, xi, yr, yi *float32, s int)

//go:noescape
func dct4PreRVV(re, im, in, tr, ti *float32, m int)

//go:noescape
func dct4PostRVV(u, re, im, tr, ti *float32, m int)

//go:noescape
func qmfAnaWindowRVV(u, x, w *float32)

//go:noescape
func qmfSynWindowRVV(out, v, w *float32)

//go:noescape
func sbrHFRowRVV(dst, x0, x1, x2, a0, a1 *complex64, n int)

//go:noescape
func sbrGainRowRVV(dst, x *complex64, gain, nq *float32, noise *complex64, n int)

//go:noescape
func psAllpassRowRVV(d, x, in2, w0, w1, w2, c *complex64, a, r *float32, n int)

//go:noescape
func psHybridFIRRVV(out, buf, flt *complex64, n int)

//go:noescape
func psMixRowRVV(l, r, s, d, hf, hd *complex64, t float32, n int)

//go:noescape
func qmfAnaPreRVV(re, im, u, tw *float32)

//go:noescape
func qmfAnaPostRVV(out *complex64, or, oi, tw *float32)

//go:noescape
func qmfSynPreRVV(re, im *float32, x *complex64)

//go:noescape
func qmfSynPostRVV(v, c, s *float32)

//go:noescape
func sbrCovRVV(cov *float64, x *complex64, n, lf int)

//go:noescape
func sbrSmoothRowRVV(dst, r0, r1, r2, r3, r4, h *float32, n int)

//go:noescape
func winAddRVV(d, a, s, w *float32, n int)

//go:noescape
func winSubRVV(d, a, s, w *float32, n int)

//go:noescape
func winSubRevRVV(d, a, s, w *float32, n int)

//go:noescape
func interleave2RVV(dst, a, b *float32, n int)

//go:noescape
func fft32RVV(xr, xi, yr, yi, tw *float32)

func dspInit() {
	fftRadix4 = func(xr, xi, yr, yi, w []float32, s, m int) {
		n := 4 * s * m
		xr, xi, yr, yi, w = xr[:n], xi[:n], yr[:n], yi[:n], w[:6*m]
		if s == 1 {
			fft4FirstRVV(&xr[0], &xi[0], &yr[0], &yi[0], &w[0], m)
		} else {
			fft4RVV(&xr[0], &xi[0], &yr[0], &yi[0], &w[0], s, m)
		}
	}

	fftRadix2 = func(xr, xi, yr, yi, w []float32, s, m int) {
		n := 2 * s * m
		xr, xi, yr, yi, w = xr[:n], xi[:n], yr[:n], yi[:n], w[:2*m]
		if m == 1 {
			fft2RVV(&xr[0], &xi[0], &yr[0], &yi[0], s)
		} else {
			fftRadix2Go(xr, xi, yr, yi, w, s, m)
		}
	}

	dct4Pre = func(re, im, in, tr, ti []float32) {
		h := len(in) / 2
		re, im, tr, ti = re[:h], im[:h], tr[:h], ti[:h]
		dct4PreRVV(&re[0], &im[0], &in[0], &tr[0], &ti[0], len(in))
	}

	dct4Post = func(u, re, im, tr, ti []float32) {
		h := len(u) / 2
		re, im, tr, ti = re[:h], im[:h], tr[:h], ti[:h]
		dct4PostRVV(&u[0], &re[0], &im[0], &tr[0], &ti[0], len(u))
	}

	qmfAnaWindow = func(u *[64]float32, x []float32, w *[320]float32) {
		qmfAnaWindowRVV(&u[0], &x[:320][0], &w[0])
	}

	qmfSynWindow = func(out, v []float32) {
		qmfSynWindowRVV(&out[:64][0], &v[:1280][0], &qmfWindow[0])
	}

	sbrHFRow = func(dst, x0, x1, x2, a0, a1 []complex64) {
		if n := len(dst); n > 0 {
			sbrHFRowRVV(&dst[0], &x0[:n][0], &x1[:n][0], &x2[:n][0], &a0[:n][0], &a1[:n][0], n)
		}
	}

	sbrGainRow = func(dst, x []complex64, g, q []float32, noise []complex64) {
		if n := len(dst); n > 0 {
			sbrGainRowRVV(&dst[0], &x[:n][0], &g[:n][0], &q[:n][0], &noise[:n][0], n)
		}
	}

	psAllpassRow = func(d, x, in2, w0, w1, w2, c []complex64, a, r []float32) {
		if n := len(d); n > 0 {
			psAllpassRowRVV(&d[0], &x[:n][0], &in2[:n][0], &w0[:n][0], &w1[:n][0], &w2[:n][0], &c[:4*psAllpass34][0], &a[:3*psAllpass34][0], &r[:n][0], n)
		}
	}

	psHybridFIR = func(out, buf []complex64, flt *[13]complex64) {
		if n := len(out); n > 0 {
			psHybridFIRRVV(&out[0], &buf[:n+12][0], &flt[0], n)
		}
	}

	psMixRow = func(l, r, s, d, hf, hd []complex64, t float32) {
		if n := len(l); n > 0 {
			psMixRowRVV(&l[0], &r[:n][0], &s[:n][0], &d[:n][0], &hf[:4*psMaxHyb][0], &hd[:4*psMaxHyb][0], t, n)
		}
	}

	qmfAnaPre = func(re, im *[32]float32, u *[64]float32, tw *[6][32]float32) {
		qmfAnaPreRVV(&re[0], &im[0], &u[0], &tw[0][0])
	}

	qmfAnaPost = func(out *[32]complex64, or, oi *[32]float32, tw *[6][32]float32) {
		qmfAnaPostRVV(&out[0], &or[0], &oi[0], &tw[0][0])
	}

	qmfSynPre = func(re, im *[64]float32, x *[64]complex64) {
		qmfSynPreRVV(&re[0], &im[0], &x[0])
	}

	qmfSynPost = func(v *[128]float32, c, s *[64]float32) {
		qmfSynPostRVV(&v[0], &c[0], &s[0])
	}

	sbrCov = func(cov *[8][32]float64, xl *[sbrCols][32]complex64, lo, hi, lf int) {
		if hi > lo {
			sbrCovRVV(&cov[0][lo], &xl[0][lo], hi-lo, lf)
		}
	}

	sbrSmoothRow = func(dst, r0, r1, r2, r3, r4 []float32) {
		if n := len(dst); n > 0 {
			sbrSmoothRowRVV(&dst[0], &r0[:n][0], &r1[:n][0], &r2[:n][0], &r3[:n][0], &r4[:n][0], &sbrHSmooth[0], n)
		}
	}

	winAdd = func(d, a, s, w []float32) {
		if n := len(d); n > 0 {
			winAddRVV(&d[0], &a[:n][0], &s[:n][0], &w[:n][0], n)
		}
	}

	winSub = func(d, a, s, w []float32) {
		if n := len(d); n > 0 {
			winSubRVV(&d[0], &a[:n][0], &s[:n][0], &w[:n][0], n)
		}
	}

	winSubRev = func(d, a, s, w []float32) {
		if n := len(d); n > 0 {
			winSubRevRVV(&d[0], &a[:n][0], &s[:n][0], &w[:n][0], n)
		}
	}

	interleave2 = func(dst, a, b []float32) {
		if n := len(a); n > 0 {
			interleave2RVV(&dst[:2*n][0], &a[0], &b[:n][0], n)
		}
	}

	fft32 = func(xr, xi, yr, yi []float32, tw *[12][8]float32) {
		fft32RVV(&xr[:32][0], &xi[:32][0], &yr[:32][0], &yi[:32][0], &tw[0][0])
	}
}
