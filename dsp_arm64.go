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

func dspInit() {
	fftRadix4 = func(xr, xi, yr, yi, w []float32, s, m int) {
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
		if m == 1 && s%4 == 0 {
			fft2NEON(&xr[0], &xi[0], &yr[0], &yi[0], s)
		} else {
			fftRadix2Go(xr, xi, yr, yi, w, s, m)
		}
	}

	dct4Pre = func(re, im, in, tr, ti []float32) {
		if len(in)%16 == 0 {
			dct4PreNEON(&re[0], &im[0], &in[0], &tr[0], &ti[0], len(in))
		} else {
			dct4PreGo(re, im, in, tr, ti)
		}
	}

	dct4Post = func(u, re, im, tr, ti []float32) {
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
}
