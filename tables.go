package aac

import (
	"math"
	"slices"
	"sync"
)

var sampleRates = [13]int{96000, 88200, 64000, 48000, 44100, 32000, 24000, 22050, 16000, 12000, 11025, 8000, 7350}

var tnsMaxBandsLong = [13]int{31, 31, 34, 40, 42, 51, 46, 46, 42, 42, 42, 39, 39}

var tnsMaxBandsShort = [13]int{9, 9, 10, 14, 14, 14, 14, 14, 14, 14, 14, 14, 14}

func rateIndex(rate int) int {
	switch {
	case rate >= 92017:
		return 0
	case rate >= 75132:
		return 1
	case rate >= 55426:
		return 2
	case rate >= 46009:
		return 3
	case rate >= 37566:
		return 4
	case rate >= 27713:
		return 5
	case rate >= 23004:
		return 6
	case rate >= 18783:
		return 7
	case rate >= 13856:
		return 8
	case rate >= 11502:
		return 9
	case rate >= 9391:
		return 10
	}

	return 11
}

const iqOff = 8192 + 16

var (
	tablesOnce sync.Once
	invQuant   [2 * iqOff]float32
	pow2SF     [256]float32
	frameSets  [2]frameSet
)

type frameSet struct {
	long     [2][]float32
	short    [2][]float32
	longR    [2][]float32
	shortR   [2][]float32
	startR   [2][]float32
	stop     [2][]float32
	zero     []float32
	ones     []float32
	swbLong  [13][]uint16
	swbShort [13][]uint16
}

func frameSetFor(frame int) *frameSet {
	if frame == 960 {
		return &frameSets[1]
	}

	return &frameSets[0]
}

func truncateSWB(t []uint16, end uint16) []uint16 {
	var o []uint16
	for _, v := range t {
		if v >= end {
			break
		}
		o = append(o, v)
	}

	return append(o, end)
}

var exp2QuarterTab = func() (t [1024]float32) {
	for i := range t {
		t[i] = float32(math.Exp2(float64(i-512) / 4))
	}

	return t
}()

func exp2Quarter(x int) float32 {
	if uint(x+512) < uint(len(exp2QuarterTab)) {
		return exp2QuarterTab[x+512]
	}

	return float32(math.Exp2(float64(x) / 4))
}

func initTables() {
	tablesOnce.Do(func() {
		for i := range iqOff {
			v := float32(math.Pow(float64(i), 4.0/3.0))
			invQuant[iqOff+i] = v
			invQuant[iqOff-i] = -v
		}

		for i := range pow2SF {
			pow2SF[i] = float32(math.Exp2(float64(i-100) / 4))
		}

		for i, frame := range []int{1024, 960} {
			fs := &frameSets[i]
			for shape := range 2 {
				fs.long[shape] = make([]float32, frame)
				fs.short[shape] = make([]float32, frame/8)
			}
			sineWindow(fs.long[0])
			sineWindow(fs.short[0])
			kbdWindow(fs.long[1], 4)
			kbdWindow(fs.short[1], 6)

			sw, mid := frame/8, (frame-frame/8)/2
			fs.zero, fs.ones = make([]float32, frame), make([]float32, frame)
			for i := range fs.ones {
				fs.ones[i] = 1
			}
			for shape := range 2 {
				fs.longR[shape] = slices.Clone(fs.long[shape])
				slices.Reverse(fs.longR[shape])
				fs.shortR[shape] = slices.Clone(fs.short[shape])
				slices.Reverse(fs.shortR[shape])

				start, stop := make([]float32, frame), make([]float32, frame)
				for i := range mid {
					start[i] = 1
				}
				copy(start[mid:], fs.shortR[shape])
				copy(stop[mid:], fs.short[shape])
				for i := mid + sw; i < frame; i++ {
					stop[i] = 1
				}
				fs.startR[shape], fs.stop[shape] = start, stop
			}

			for r := range swbOffsetLong {
				fs.swbLong[r] = truncateSWB(swbOffsetLong[r], uint16(frame))
				fs.swbShort[r] = truncateSWB(swbOffsetShort[r], uint16(frame/8))
			}
		}
	})
}

func sineWindow(w []float32) {
	n := 2 * len(w)
	for i := range w {
		w[i] = float32(math.Sin(math.Pi / float64(n) * (float64(i) + 0.5)))
	}
}

func besselI0(x float64) float64 {
	sum, term := 1.0, 1.0
	for k := 1; k < 64; k++ {
		term *= (x / 2 / float64(k)) * (x / 2 / float64(k))
		sum += term
		if term < sum*1e-17 {
			break
		}
	}

	return sum
}

func kbdWindow(w []float32, alpha float64) {
	half := len(w)
	n := 2 * half
	k := make([]float64, half+1)

	var total float64
	for i := 0; i <= half; i++ {
		r := (float64(i) - float64(n)/4) / (float64(n) / 4)
		k[i] = besselI0(math.Pi * alpha * math.Sqrt(1-r*r))
		total += k[i]
	}

	var sum float64
	for i := range half {
		sum += k[i]
		w[i] = float32(math.Sqrt(sum / total))
	}
}
