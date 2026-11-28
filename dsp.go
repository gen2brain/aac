package aac

var (
	fftRadix2 = fftRadix2Go
	fftRadix4 = fftRadix4Go
	dct4Pre   = dct4PreGo
	dct4Post  = dct4PostGo

	fft32 func(xr, xi, yr, yi []float32, tw *[12][8]float32)

	winAdd    = winAddGo
	winSub    = winSubGo
	winSubRev = winSubRevGo

	interleave2 = interleave2Go

	qmfAnaWindow = qmfAnaWindowGo
	qmfSynWindow = qmfSynWindowGo
	qmfAnaPre    = qmfAnaPreGo
	qmfAnaPost   = qmfAnaPostGo
	qmfSynPre    = qmfSynPreGo
	qmfSynPost   = qmfSynPostGo

	sbrHFRow     = sbrHFRowGo
	sbrGainRow   = sbrGainRowGo
	sbrCov       = sbrCovGo
	sbrSmoothRow = sbrSmoothRowGo
	psAllpassRow = psAllpassRowGo
	psHybridFIR  = psHybridFIRGo
	psMixRow     = psMixRowGo
)

func init() {
	dspInit()
}
