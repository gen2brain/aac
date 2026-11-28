package aac

var (
	fftRadix2 = fftRadix2Go
	fftRadix4 = fftRadix4Go
	dct4Pre   = dct4PreGo
	dct4Post  = dct4PostGo

	qmfAnaWindow = qmfAnaWindowGo
	qmfSynWindow = qmfSynWindowGo
)

func init() {
	dspInit()
}
