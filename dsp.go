package aac

var (
	fftRadix2 = fftRadix2Go
	fftRadix4 = fftRadix4Go
	dct4Pre   = dct4PreGo
	dct4Post  = dct4PostGo

	qmfAnaWindow = qmfAnaWindowGo
	qmfSynWindow = qmfSynWindowGo

	sbrHFRow     = sbrHFRowGo
	sbrGainRow   = sbrGainRowGo
	psAllpassRow = psAllpassRowGo
	psHybridFIR  = psHybridFIRGo
	psMixRow     = psMixRowGo
)

func init() {
	dspInit()
}
