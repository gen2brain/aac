package aac

import (
	"bytes"
	"compress/gzip"
	"encoding/binary"
	"encoding/hex"
	"errors"
	"fmt"
	"io"
	"maps"
	"math"
	"math/rand/v2"
	"os"
	"path/filepath"
	"runtime"
	"slices"
	"strings"
	"testing"
	"testing/iotest"
)

func TestIMDCT(t *testing.T) {
	for _, n := range []int{240, 256, 1920, 2048} {
		m := n / 2
		tr := newIMDCT(n, 1.0/float64(m))

		rng := rand.New(rand.NewPCG(1, uint64(n)))
		in := make([]float32, m)
		for i := range in {
			in[i] = float32(rng.Float64()*2 - 1)
		}

		got := make([]float32, n)
		tr.transform(got, in)

		var maxErr float64
		for i := range n {
			var sum float64
			for k := range m {
				sum += float64(in[k]) * math.Cos(2*math.Pi/float64(n)*(float64(i)+float64(m+1)/2)*(float64(k)+0.5))
			}
			sum *= 2 / float64(n)
			maxErr = max(maxErr, math.Abs(sum-float64(got[i])))
		}

		if maxErr > 1e-5 {
			t.Errorf("n=%d: max error %g", n, maxErr)
		}
	}
}

func TestTables(t *testing.T) {
	sizes := [12]int{121, 81, 81, 81, 81, 81, 81, 64, 64, 169, 169, 289}
	for i, cb := range codebooks {
		if len(cb.lens) != sizes[i] || len(cb.codes) != sizes[i] {
			t.Errorf("codebook %d: %d entries", i, len(cb.lens))
		}
	}

	bands := [13][2]int{{41, 12}, {41, 12}, {47, 12}, {49, 14}, {49, 14}, {51, 14}, {47, 15}, {47, 15}, {43, 15}, {43, 15}, {43, 15}, {40, 15}, {40, 15}}
	for i, b := range bands {
		if len(swbOffsetLong[i])-1 != b[0] || len(swbOffsetShort[i])-1 != b[1] {
			t.Errorf("rate %d: %d/%d bands", sampleRates[i], len(swbOffsetLong[i])-1, len(swbOffsetShort[i])-1)
		}
	}

	initTables()
	var wins [][]float32
	for _, fs := range frameSets {
		wins = append(wins, fs.long[0], fs.long[1], fs.short[0], fs.short[1])
	}
	for _, w := range wins {
		n := len(w)
		for i := range n {
			if s := w[i]*w[i] + w[n-1-i]*w[n-1-i]; math.Abs(float64(s)-1) > 1e-6 {
				t.Fatalf("window %d not power complementary at %d: %g", n, i, s)
			}
		}
	}

	if math.Abs(float64(frameSets[0].long[1][0])-0.00029256153483765) > 1e-9 || math.Abs(float64(frameSets[0].short[1][0])-4.3795704094127e-05) > 1e-9 {
		t.Errorf("KBD windows: %g %g", frameSets[0].long[1][0], frameSets[0].short[1][0])
	}
}

func decodeADTS(t testing.TB, data []byte) ([]float32, Config, error) {
	var dec *Decoder
	var pcm []float32

	for len(data) > 0 {
		h, err := ParseADTS(data)
		if err != nil {
			return pcm, Config{}, err
		}

		if dec == nil {
			if dec, err = NewDecoder(h.Config); err != nil {
				return pcm, Config{}, err
			}
		}

		if pcm, err = dec.DecodeADTS(pcm, data[:min(h.FrameLength, len(data))]); err != nil {
			return pcm, dec.Config(), err
		}

		data = data[min(h.FrameLength, len(data)):]
	}

	if dec == nil {
		return nil, Config{}, ErrInvalid
	}

	return pcm, dec.Config(), nil
}

func readRef(t *testing.T, path string) []int16 {
	f, err := os.Open(path)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()

	z, err := gzip.NewReader(f)
	if err != nil {
		t.Fatal(err)
	}

	b, err := io.ReadAll(z)
	if err != nil {
		t.Fatal(err)
	}

	ref := make([]int16, len(b)/2)
	for i := range ref {
		ref[i] = int16(binary.LittleEndian.Uint16(b[2*i:]))
	}

	return ref
}

func toS16(v float32) int16 {
	return int16(max(-32768, min(32767, math.RoundToEven(float64(v)*32768))))
}

var clipChannels = map[string]int{
	"fdk_24000": 2, "fdk_32000": 2, "fdk_48000_51": 6, "fdk_48000_71": 8, "fdk_64000": 2, "fdk_96000": 2,
	"is_44100": 2, "lc_44100": 2, "mono_7350": 1, "mono_8000": 1, "pns_11025": 2, "quad_48000": 4,
	"he_44100": 2, "he_mono_32000": 2, "he_smooth_44100": 2, "hev2_44100": 2,
}

func TestDecodeReference(t *testing.T) {
	files, _ := filepath.Glob("testdata/*.aac")
	if len(files) != len(clipChannels) {
		t.Fatalf("%d clips in testdata, want %d", len(files), len(clipChannels))
	}

	for _, file := range files {
		name := strings.TrimSuffix(filepath.Base(file), ".aac")
		t.Run(name, func(t *testing.T) {
			data, err := os.ReadFile(file)
			if err != nil {
				t.Fatal(err)
			}

			pcm, cfg, err := decodeADTS(t, data)
			if err != nil {
				t.Fatal(err)
			}

			ref := readRef(t, strings.TrimSuffix(file, ".aac")+".s16.gz")
			if len(pcm) != len(ref) {
				t.Fatalf("%d samples, want %d", len(pcm), len(ref))
			}

			nch := cfg.Channels
			if nch != clipChannels[name] {
				t.Fatalf("%d channels, want %d", nch, clipChannels[name])
			}

			if strings.HasPrefix(name, "pns") {
				checkEnergy(t, pcm, ref, nch)
				return
			}

			bad := 0
			for i, v := range pcm {
				if d := int(toS16(v)) - int(ref[i]); d < -1 || d > 1 {
					if bad == 0 {
						t.Errorf("sample %d (channel %d): %d, want %d", i/nch, i%nch, toS16(v), ref[i])
					}
					bad++
				}
			}
			if bad > 0 {
				t.Errorf("%d of %d samples off by more than one", bad, len(pcm))
			}
		})
	}
}

func checkEnergy(t *testing.T, pcm []float32, ref []int16, nch int) {
	const block = 256
	for c := range nch {
		for s := 0; s+block*nch <= len(pcm); s += block * nch {
			var got, want float64
			for i := s + c; i < s+block*nch; i += nch {
				got += float64(pcm[i]) * float64(pcm[i]) * 32768 * 32768
				want += float64(ref[i]) * float64(ref[i])
			}
			if want < 1e4 {
				continue
			}
			if db := 10 * math.Log10(got/want); math.Abs(db) > 1 {
				t.Errorf("channel %d at %d: energy off by %.2f dB", c, s/nch, db)
			}
		}
	}
}

func readAll(t *testing.T, r *Reader, chunk int) []float32 {
	var out []float32
	buf := make([]float32, chunk)
	for {
		n, err := r.Read(buf)
		out = append(out, buf[:n]...)
		if err == io.EOF {
			return out
		}
		if err != nil {
			t.Fatal(err)
		}
	}
}

func readerClips(t *testing.T) map[string][]byte {
	files, _ := filepath.Glob("testdata/*.aac")
	clips := map[string][]byte{}
	for _, f := range files {
		data, err := os.ReadFile(f)
		if err != nil {
			t.Fatal(err)
		}
		clips[strings.TrimSuffix(filepath.Base(f), ".aac")] = data
	}
	clips["lc_44100_blocks"] = adtsBlocks(t, clips["lc_44100"], false)
	clips["lc_44100_blocks_crc"] = adtsBlocks(t, clips["lc_44100"], true)

	return clips
}

func TestReader(t *testing.T) {
	clips := readerClips(t)
	for _, name := range slices.Sorted(maps.Keys(clips)) {
		data := clips[name]
		want, _, err := decodeADTS(t, data)
		if err != nil {
			t.Fatal(name, err)
		}
		for _, wrap := range []func(io.Reader) io.Reader{func(r io.Reader) io.Reader { return r }, iotest.OneByteReader, iotest.HalfReader} {
			r, err := NewReader(wrap(bytes.NewReader(data)))
			if err != nil {
				t.Fatal(name, err)
			}
			ch := r.Config().Channels
			if want := clipChannels[strings.Split(name, "_blocks")[0]]; ch != want {
				t.Fatalf("%s: %d channels, want %d", name, ch, want)
			}
			got := readAll(t, r, 997)
			if !slices.Equal(got, want) {
				t.Fatalf("%s: reader gave %d samples, decoder %d", name, len(got), len(want))
			}
			if n := r.Length(); n != int64(len(want)/ch) {
				t.Fatalf("%s: length %d, want %d", name, n, len(want)/ch)
			}
			if pos, _ := r.Seek(0, io.SeekCurrent); pos != int64(len(want)/ch) {
				t.Fatalf("%s: position %d after reading everything, want %d", name, pos, len(want)/ch)
			}
		}
	}
}

func TestReaderSeek(t *testing.T) {
	rng := rand.New(rand.NewPCG(1, 2))
	clips := readerClips(t)
	for _, name := range slices.Sorted(maps.Keys(clips)) {
		data := clips[name]
		want, cfg, err := decodeADTS(t, data)
		if err != nil {
			t.Fatal(name, err)
		}
		r, err := NewReader(bytes.NewReader(data))
		if err != nil {
			t.Fatal(name, err)
		}
		ch := int64(r.Config().Channels)
		total := r.Length()
		if total != int64(len(want))/ch {
			t.Fatalf("%s: length %d before reading, want %d", name, total, int64(len(want))/ch)
		}
		targets := []int64{0, total - 1, total, 1, total / 2}
		for _, at := range []int64{10*2048 + 100, 10*2048 - 1} {
			if at < total {
				targets = append(targets, at)
			}
		}
		for range 12 {
			targets = append(targets, rng.Int64N(total))
		}
		for i, at := range targets {
			var got int64
			switch i % 3 {
			case 0:
				got, err = r.Seek(at, io.SeekStart)
			case 1:
				got, err = r.Seek(at-total, io.SeekEnd)
			default:
				cur, _ := r.Seek(0, io.SeekCurrent)
				got, err = r.Seek(at-cur, io.SeekCurrent)
			}
			if err != nil || got != at {
				t.Fatalf("%s: seek to %d gave %d, %v", name, at, got, err)
			}
			rest := readAll(t, r, 1499)
			ref := want[at*ch:]
			if len(rest) != len(ref) {
				t.Fatalf("%s: %d samples after seeking to %d, want %d", name, len(rest), at, len(ref))
			}
			if !cfg.SBR {
				if !slices.Equal(rest, ref) {
					t.Fatalf("%s: samples after seeking to %d differ", name, at)
				}
				continue
			}
			var sig, noise float64
			for j := range min(int64(len(rest)), 2048*ch) {
				e := float64(rest[j] - ref[j])
				sig += float64(ref[j]) * float64(ref[j])
				noise += e * e
			}
			if noise > 0 && 10*math.Log10(sig/noise) < 40 {
				t.Fatalf("%s: %.1f dB from the sequential decode after seeking to %d", name, 10*math.Log10(sig/noise), at)
			}
			for c := range ch {
				var e1, e2 float64
				for j := c; j < min(int64(len(rest)), 2048*ch); j += ch {
					e1 += float64(rest[j]) * float64(rest[j])
					e2 += float64(ref[j]) * float64(ref[j])
				}
				if e2 > 1e-6 && math.Abs(10*math.Log10(e1/e2)) > 1 {
					t.Fatalf("%s: channel %d energy %.2f dB off the sequential decode after seeking to %d", name, c, 10*math.Log10(e1/e2), at)
				}
			}
		}
		u, err := NewReader(iotest.HalfReader(bytes.NewReader(data)))
		if err != nil {
			t.Fatal(err)
		}
		if _, err := u.Seek(1, io.SeekStart); err != ErrUnsupported {
			t.Fatalf("%s: seek on an unseekable reader: %v", name, err)
		}
	}
}

func TestReaderSync(t *testing.T) {
	data, err := os.ReadFile("testdata/lc_44100.aac")
	if err != nil {
		t.Fatal(err)
	}
	want, _, err := decodeADTS(t, data)
	if err != nil {
		t.Fatal(err)
	}
	first, err := ParseADTS(data)
	if err != nil {
		t.Fatal(err)
	}
	inner := append(bytes.Clone(data[:first.FrameLength]), data[:7]...)
	id3 := append([]byte{'I', 'D', '3', 3, 0, 0, 0, 0, byte(len(inner) >> 7), byte(len(inner) & 0x7f)}, inner...)
	var junk []byte
	rest := data
	for k := 0; len(rest) > 0; k++ {
		h, err := ParseADTS(rest)
		if err != nil {
			t.Fatal(err)
		}
		junk = append(junk, rest[:h.FrameLength]...)
		if k%3 == 1 {
			junk = append(junk, 0xff, 0xf1, 0x00, data[3]&0xc0, 0x01, 0x3f, 0xfc, 0x00, 0x00)
		}
		rest = rest[h.FrameLength:]
	}
	fake := append(bytes.Clone(data[:7]), 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
	fake[3], fake[4], fake[5] = fake[3]&^3, 12>>3, fake[5]&0x1f|12&7<<5
	stream := append(append(append(id3, fake...), junk...), append([]byte("TAG"), make([]byte, 125)...)...)
	for _, wrap := range []func(io.Reader) io.Reader{func(r io.Reader) io.Reader { return r }, iotest.OneByteReader} {
		r, err := NewReader(wrap(bytes.NewReader(stream)))
		if err != nil {
			t.Fatal(err)
		}
		if got := readAll(t, r, 4096); !slices.Equal(got, want) {
			t.Fatalf("with tags and junk: %d samples, want %d", len(got), len(want))
		}
	}
}

func TestReaderSilence(t *testing.T) {
	data, err := os.ReadFile("testdata/lc_44100.aac")
	if err != nil {
		t.Fatal(err)
	}
	data = bytes.Clone(data)
	want, _, err := decodeADTS(t, data)
	if err != nil {
		t.Fatal(err)
	}
	var offs []int
	for off := 0; off < len(data); {
		h, err := ParseADTS(data[off:])
		if err != nil {
			t.Fatal(err)
		}
		offs = append(offs, off)
		off += h.FrameLength
	}
	h, _ := ParseADTS(data[offs[3]:])
	for i := offs[3] + h.HeaderLength; i < offs[3]+h.FrameLength; i++ {
		data[i] = 0xff
	}
	d, _ := NewDecoder(h.Config)
	if _, err := d.DecodeADTS(nil, data[offs[3]:offs[3]+h.FrameLength]); err == nil {
		t.Fatal("the corrupted frame decodes")
	}
	r, err := NewReader(bytes.NewReader(data))
	if err != nil {
		t.Fatal(err)
	}
	got := readAll(t, r, 1000)
	if len(got) != len(want) {
		t.Fatalf("%d samples with a corrupted frame, want %d", len(got), len(want))
	}
	n := 1024 * r.Config().Channels
	for i, v := range got[3*n : 4*n] {
		if v != 0 {
			t.Fatalf("sample %d of the corrupted frame is %v, want silence", i, v)
		}
	}
	if !slices.Equal(got[:3*n], want[:3*n]) {
		t.Fatal("the frames before the corrupted one differ")
	}
}

func TestReset(t *testing.T) {
	for _, name := range []string{"pns_11025", "he_44100", "hev2_44100", "fdk_48000_71"} {
		data, err := os.ReadFile("testdata/" + name + ".aac")
		if err != nil {
			t.Fatal(err)
		}

		h, err := ParseADTS(data)
		if err != nil {
			t.Fatal(err)
		}
		d, err := NewDecoder(h.Config)
		if err != nil {
			t.Fatal(err)
		}

		run := func() []float32 {
			var pcm []float32
			for b := data; len(b) > 0; {
				h, err := ParseADTS(b)
				if err != nil {
					t.Fatal(err)
				}
				if pcm, err = d.DecodeADTS(pcm, b[:h.FrameLength]); err != nil {
					t.Fatal(err)
				}
				b = b[h.FrameLength:]
			}

			return pcm
		}

		first := run()
		d.Reset()
		second := run()

		if !slices.Equal(first, second) {
			t.Errorf("%s: output after Reset differs", name)
		}
	}
}

func TestADTSCRC(t *testing.T) {
	data, err := os.ReadFile("testdata/lc_44100.aac")
	if err != nil {
		t.Fatal(err)
	}

	want, _, err := decodeADTS(t, data)
	if err != nil {
		t.Fatal(err)
	}

	var crc []byte
	for len(data) > 0 {
		h, err := ParseADTS(data)
		if err != nil {
			t.Fatal(err)
		}

		hdr := append([]byte(nil), data[:7]...)
		hdr[1] &^= 1
		n := h.FrameLength + 2
		hdr[3] = hdr[3]&^3 | byte(n>>11)
		hdr[4] = byte(n >> 3)
		hdr[5] = hdr[5]&0x1f | byte(n&7)<<5

		crc = append(crc, hdr...)
		crc = append(crc, 0xde, 0xad)
		crc = append(crc, data[7:h.FrameLength]...)
		data = data[h.FrameLength:]
	}

	h, _ := ParseADTS(crc)
	if !h.CRC || h.HeaderLength != 9 {
		t.Fatalf("header %+v", h)
	}

	got, _, err := decodeADTS(t, crc)
	if err != nil {
		t.Fatal(err)
	}

	if len(got) != len(want) {
		t.Fatalf("%d samples, want %d", len(got), len(want))
	}
	for i := range got {
		if got[i] != want[i] {
			t.Fatalf("sample %d differs", i)
		}
	}
}

func adtsBlocks(t *testing.T, data []byte, crc bool) []byte {
	var raws [][]byte
	var hdr []byte
	for len(data) > 0 {
		h, err := ParseADTS(data)
		if err != nil {
			t.Fatal(err)
		}
		hdr = data[:7]
		raws = append(raws, data[7:h.FrameLength])
		data = data[h.FrameLength:]
	}

	var out []byte
	for i := 0; i < len(raws); i += 2 {
		blocks := raws[i:min(i+2, len(raws))]
		var body []byte
		if crc && len(blocks) > 1 {
			body = append(body, 0, 0, 0, 0)
		}
		for _, r := range blocks {
			body = append(body, r...)
			if crc && len(blocks) > 1 {
				body = append(body, 0xbe, 0xef)
			}
		}
		if crc && len(blocks) == 1 {
			body = append([]byte{0xbe, 0xef}, body...)
		}

		h := append([]byte(nil), hdr...)
		if crc {
			h[1] &^= 1
		}
		n := len(h) + len(body)
		h[3] = h[3]&^3 | byte(n>>11)
		h[4] = byte(n >> 3)
		h[5] = h[5]&0x1f | byte(n&7)<<5
		h[6] = h[6]&^3 | byte(len(blocks)-1)
		out = append(out, h...)
		out = append(out, body...)
	}

	return out
}

func TestADTSBlocks(t *testing.T) {
	data, err := os.ReadFile("testdata/lc_44100.aac")
	if err != nil {
		t.Fatal(err)
	}

	want, _, err := decodeADTS(t, data)
	if err != nil {
		t.Fatal(err)
	}

	for _, crc := range []bool{false, true} {
		got, _, err := decodeADTS(t, adtsBlocks(t, data, crc))
		if err != nil {
			t.Fatalf("crc=%v: %v", crc, err)
		}
		if !slices.Equal(got, want) {
			t.Fatalf("crc=%v: multi-block output differs (%d samples, want %d)", crc, len(got), len(want))
		}
	}
}

func TestADTSErrors(t *testing.T) {
	data, err := os.ReadFile("testdata/lc_44100.aac")
	if err != nil {
		t.Fatal(err)
	}
	h, err := ParseADTS(data)
	if err != nil {
		t.Fatal(err)
	}
	frame := data[:h.FrameLength]

	mod := func(f func(b []byte)) []byte {
		b := slices.Clone(frame)
		f(b)
		return b
	}
	for name, b := range map[string][]byte{
		"short":    frame[:6],
		"sync":     mod(func(b []byte) { b[0] = 0 }),
		"rate":     mod(func(b []byte) { b[2] = b[2]&^0x3c | 13<<2 }),
		"length":   mod(func(b []byte) { b[3] &^= 3; b[4] = 0; b[5] &= 0x1f }),
		"crc size": mod(func(b []byte) { b[1] &^= 1; b[3] &^= 3; b[4] = 1; b[5] &= 0x1f }),
	} {
		if _, err := ParseADTS(b); !errors.Is(err, ErrInvalid) {
			t.Errorf("%s: %v, want ErrInvalid", name, err)
		}
	}

	dec, err := NewDecoder(h.Config)
	if err != nil {
		t.Fatal(err)
	}
	other := mod(func(b []byte) { b[2] = b[2]&^0x3c | 3<<2 })
	if _, err := dec.DecodeADTS(nil, other); !errors.Is(err, ErrInvalid) {
		t.Errorf("rate change: %v, want ErrInvalid", err)
	}
	if _, err := dec.DecodeADTS(nil, frame[:h.FrameLength-1]); !errors.Is(err, ErrInvalid) {
		t.Errorf("truncated frame: %v, want ErrInvalid", err)
	}
}

func TestParseConfig(t *testing.T) {
	tests := []struct {
		asc      string
		aot      int
		rate     int
		ext      int
		channels int
		sbr, ps  bool
	}{
		{"1210", 2, 44100, 0, 2, false, false},
		{"121056e500", 2, 44100, 0, 2, false, false},
		{"139056e5a0", 2, 22050, 44100, 2, true, false},
		{"2b920800", 2, 22050, 44100, 2, true, false},
		{"eb8a0800", 2, 22050, 44100, 1, true, true},
		{"138856e5a54880", 2, 22050, 44100, 1, true, true},
		{"12000504040021100d4c61766336332e32342e31303056e500", 2, 44100, 0, 4, false, false},
		{"1188", 2, 48000, 0, 1, false, false},
		{"1780562208", 2, 44100, 0, 1, false, false},
	}

	for _, tt := range tests {
		b, _ := hex.DecodeString(tt.asc)
		c, err := ParseConfig(b)
		if err != nil {
			t.Errorf("%s: %v", tt.asc, err)
			continue
		}

		if c.ObjectType != tt.aot || c.SampleRate != tt.rate || c.ExtSampleRate != tt.ext || c.Channels != tt.channels || c.SBR != tt.sbr || c.PS != tt.ps {
			t.Errorf("%s: %+v", tt.asc, c)
		}
	}

	for _, asc := range []string{"", "12", "1780", "1278", "6a10"} {
		b, _ := hex.DecodeString(asc)
		if _, err := ParseConfig(b); err == nil {
			t.Errorf("%q: no error", asc)
		}
	}

	b, _ := hex.DecodeString("2b920800")
	c, _ := ParseConfig(b)
	if _, err := NewDecoder(c); err != nil {
		t.Errorf("HE-AAC: %v", err)
	}

	b, _ = hex.DecodeString("eb8a0800")
	c, _ = ParseConfig(b)
	if d, err := NewDecoder(c); err != nil || d.Config().Channels != 2 {
		t.Errorf("HE-AAC v2: %v", err)
	}
}

func TestPCEOrder(t *testing.T) {
	b, _ := hex.DecodeString("12000504040021100d4c61766336332e32342e31303056e500")
	c, err := ParseConfig(b)
	if err != nil {
		t.Fatal(err)
	}

	d, err := NewDecoder(c)
	if err != nil {
		t.Fatal(err)
	}

	want := []slot{{kind: elemCPE, tag: 0, ch: [2]int{0, 1}}, {kind: elemCPE, tag: 1, ch: [2]int{2, 3}}}
	if len(d.slots) != len(want) {
		t.Fatalf("slots %v", d.slots)
	}
	for i := range want {
		if d.slots[i] != want[i] {
			t.Errorf("slot %d: %v, want %v", i, d.slots[i], want[i])
		}
	}
}

func TestCorrupt(t *testing.T) {
	files, _ := filepath.Glob("testdata/*.aac")
	rng := rand.New(rand.NewPCG(3, 4))

	for _, file := range files {
		data, err := os.ReadFile(file)
		if err != nil {
			t.Fatal(err)
		}

		for range 200 {
			b := bytes.Clone(data)
			for range 1 + rng.IntN(8) {
				i := rng.IntN(len(b))
				b[i] ^= byte(1 << rng.IntN(8))
			}
			decodeADTS(t, b)

			decodeADTS(t, data[:rng.IntN(len(data))])
		}
	}
}

func FuzzReader(f *testing.F) {
	files, _ := filepath.Glob("testdata/*.aac")
	for _, file := range files {
		if data, err := os.ReadFile(file); err == nil {
			f.Add(data[:min(len(data), 4096)])
		}
	}
	f.Fuzz(func(t *testing.T, data []byte) {
		buf := make([]float32, 4096)
		for _, src := range []io.Reader{bytes.NewReader(data), iotest.HalfReader(bytes.NewReader(data))} {
			r, err := NewReader(src)
			if err != nil {
				continue
			}
			if n := r.Length(); n > 0 {
				r.Seek(n/2, io.SeekStart)
				r.Seek(-1, io.SeekEnd)
				r.Seek(0, io.SeekStart)
			}
			for range 1000 {
				if _, err := r.Read(buf); err != nil {
					break
				}
			}
		}
	})
}

func FuzzDecodeADTS(f *testing.F) {
	files, _ := filepath.Glob("testdata/*.aac")
	for _, file := range files {
		data, err := os.ReadFile(file)
		if err != nil {
			f.Fatal(err)
		}
		f.Add(data[:min(len(data), 2048)])
	}

	f.Fuzz(func(t *testing.T, data []byte) {
		decodeADTS(t, data)
	})
}

func FuzzParseConfig(f *testing.F) {
	for _, s := range []string{"1210", "139056e5a0", "eb8a0800", "12000504040021100d4c61766336332e32342e31303056e500"} {
		b, _ := hex.DecodeString(s)
		f.Add(b, []byte{0x21, 0x10, 0x04, 0x60, 0x8c, 0x1c})
	}

	f.Fuzz(func(t *testing.T, asc, au []byte) {
		c, err := ParseConfig(asc)
		if err != nil {
			return
		}

		d, err := NewDecoder(c)
		if err != nil {
			return
		}

		out, err := d.Decode(nil, au)
		c = d.Config()
		want := c.FrameLength * c.Channels
		if c.SBR {
			want = want * c.ExtSampleRate / c.SampleRate
		}
		if err == nil && len(out) != want {
			t.Fatalf("%d samples for %d channels", len(out), c.Channels)
		}
	})
}

func BenchmarkDecode(b *testing.B) {
	for _, name := range []string{"lc_44100", "fdk_48000_51", "he_44100", "hev2_44100"} {
		b.Run(name, func(b *testing.B) {
			data, err := os.ReadFile("testdata/" + name + ".aac")
			if err != nil {
				b.Fatal(err)
			}

			var frames [][]byte
			for len(data) > 0 {
				h, err := ParseADTS(data)
				if err != nil {
					b.Fatal(err)
				}
				frames = append(frames, data[:h.FrameLength])
				data = data[h.FrameLength:]
			}

			h, _ := ParseADTS(frames[0])
			d, err := NewDecoder(h.Config)
			if err != nil {
				b.Fatal(err)
			}

			pcm, _ := d.DecodeADTS(nil, frames[0])
			samples := len(pcm) / d.Config().Channels
			rate := d.Config().SampleRate
			if d.Config().SBR {
				rate = d.Config().ExtSampleRate
			}

			b.ReportAllocs()
			b.ResetTimer()

			for i := range b.N {
				if pcm, err = d.DecodeADTS(pcm[:0], frames[i%len(frames)]); err != nil {
					b.Fatal(err)
				}
			}

			b.ReportMetric(float64(b.N)*float64(samples)/float64(rate)/b.Elapsed().Seconds(), "x-realtime")
		})
	}
}

func BenchmarkKernels(b *testing.B) {
	rng := rand.New(rand.NewPCG(9, 9))
	fill := func(x []float32) {
		for i := range x {
			x[i] = float32(rng.Float64()*2 - 1)
		}
	}

	for _, n := range []int{2048, 256, 1920} {
		b.Run(fmt.Sprintf("imdct%d", n), func(b *testing.B) {
			t := newIMDCT(n, 1)
			in, out := make([]float32, n/2), make([]float32, n)
			fill(in)
			for range b.N {
				t.transform(out, in)
			}
		})
	}

	b.Run("qmfAnalysis", func(b *testing.B) {
		ana := newQMFAnalysis()
		var u [64]float32
		var w [32]complex64
		fill(u[:])
		for range b.N {
			ana.analyze(&u, &w)
		}
	})

	b.Run("qmfSynthesis", func(b *testing.B) {
		syn := newQMFSynthesis()
		var v qmfRing
		var x [64]complex64
		var out [64]float32
		for i := range x {
			x[i] = complex(float32(rng.Float64()), float32(rng.Float64()))
		}
		for range b.N {
			synthesize(syn, &v, &x, out[:])
		}
	})
}

func TestQMF(t *testing.T) {
	rng := rand.New(rand.NewPCG(5, 6))

	var u [64]float32
	for i := range u {
		u[i] = float32(rng.Float64()*2 - 1)
	}
	var got [32]complex64
	newQMFAnalysis().analyze(&u, &got)
	for k := range 32 {
		var want complex128
		for n := range 64 {
			want += complex(float64(u[n]), 0) * 2 * cis(math.Pi/64*(float64(k)+0.5)*(2*float64(n)-0.5))
		}
		if d := complex128(got[k]) - want; math.Hypot(real(d), imag(d)) > 1e-4 {
			t.Fatalf("analysis band %d: %v, want %v", k, got[k], want)
		}
	}

	for _, tc := range []struct {
		q interface {
			synthesize(x []complex64, v []float32)
		}
		bands int
		off   float64
	}{{newQMFSynthesis(), 64, 255}, {newQMFDown(), 32, 127.5}} {
		x := make([]complex64, tc.bands)
		for k := range x {
			x[k] = complex(float32(rng.Float64()*2-1), float32(rng.Float64()*2-1))
		}
		v := make([]float32, 2*tc.bands)
		tc.q.synthesize(x, v)
		for n := range v {
			var want float64
			for k := range x {
				want += real(complex128(x[k]) * cis(math.Pi/float64(2*tc.bands)*(float64(k)+0.5)*(2*float64(n)-tc.off)) / 64)
			}
			if math.Abs(float64(v[n])-want) > 1e-5 {
				t.Fatalf("%d-band synthesis sample %d: %g, want %g", tc.bands, n, v[n], want)
			}
		}
	}
}

func TestFFTKernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(7, 8))
	for _, n := range []int{16, 32, 64, 128, 512} {
		f := newFFT(n)
		re, im := make([]float32, n), make([]float32, n)
		for i := range re {
			re[i], im[i] = float32(rng.Float64()*2-1), float32(rng.Float64()*2-1)
		}

		r1, i1 := slices.Clone(re), slices.Clone(im)
		or1, oi1 := f.inverse(r1, i1)
		got := [2][]float32{slices.Clone(or1), slices.Clone(oi1)}

		r4, r2 := fftRadix4, fftRadix2
		fftRadix4, fftRadix2 = fftRadix4Go, fftRadix2Go
		r1, i1 = slices.Clone(re), slices.Clone(im)
		or1, oi1 = f.inverse(r1, i1)
		fftRadix4, fftRadix2 = r4, r2

		for c, want := range [2][]float32{or1, oi1} {
			for i := range want {
				d := math.Abs(float64(got[c][i] - want[i]))
				if runtime.GOARCH == "amd64" && d != 0 || d > 1e-5 {
					t.Fatalf("n=%d part %d index %d: %g, want %g", n, c, i, got[c][i], want[i])
				}
			}
		}
	}
}

func TestDCT4Kernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(11, 12))
	for _, m := range []int{64, 128, 1024, 960} {
		h := m / 2
		in, tr, ti := make([]float32, m), make([]float32, h), make([]float32, h)
		for _, x := range [][]float32{in, tr, ti} {
			for i := range x {
				x[i] = float32(rng.Float64()*2 - 1)
			}
		}

		check := func(name string, got, want []float32) {
			for i := range want {
				d := math.Abs(float64(got[i] - want[i]))
				if runtime.GOARCH == "amd64" && d != 0 || d > 1e-5 {
					t.Fatalf("%s m=%d index %d: %g, want %g", name, m, i, got[i], want[i])
				}
			}
		}

		re, im := make([]float32, h), make([]float32, h)
		wr, wi := make([]float32, h), make([]float32, h)
		dct4Pre(re, im, in, tr, ti)
		dct4PreGo(wr, wi, in, tr, ti)
		check("pre re", re, wr)
		check("pre im", im, wi)

		u, w := make([]float32, m), make([]float32, m)
		dct4Post(u, wr, wi, tr, ti)
		dct4PostGo(w, wr, wi, tr, ti)
		check("post", u, w)
	}
}

func TestQMFWindowKernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(13, 14))
	x := make([]float32, 1280)
	for i := range x {
		x[i] = float32(rng.Float64()*2 - 1)
	}

	exact := func(name string, got, want []float32) {
		for i := range want {
			d := math.Abs(float64(got[i] - want[i]))
			if runtime.GOARCH == "amd64" && d != 0 || d > 1e-6 {
				t.Fatalf("%s index %d: %g, want %g", name, i, got[i], want[i])
			}
		}
	}

	var u, wu [64]float32
	qmfAnaWindow(&u, x[:320], &qmfAnaWin)
	qmfAnaWindowGo(&wu, x[:320], &qmfAnaWin)
	exact("analysis", u[:], wu[:])

	out, want := make([]float32, 64), make([]float32, 64)
	qmfSynWindow(out, x)
	qmfSynWindowGo(want, x)
	exact("synthesis", out, want)
}

func TestSBRRowKernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(15, 16))
	cv := func(n int) []complex64 {
		v := make([]complex64, n)
		for i := range v {
			v[i] = complex(float32(rng.Float64()*2-1), float32(rng.Float64()*2-1))
		}
		return v
	}
	fv := func(n int) []float32 {
		v := make([]float32, n)
		for i := range v {
			v[i] = float32(rng.Float64() * 2)
		}
		return v
	}
	check := func(name string, n int, got, want []complex64) {
		for i := range want {
			d := complex128(got[i] - want[i])
			e := math.Hypot(real(d), imag(d))
			if runtime.GOARCH == "amd64" && e != 0 || e > 1e-5 {
				t.Fatalf("%s n=%d index %d: %v, want %v", name, n, i, got[i], want[i])
			}
		}
	}

	for n := 1; n <= 64; n++ {
		x0, x1, x2, a0, a1 := cv(n), cv(n), cv(n), cv(n), cv(n)
		got, want := make([]complex64, n), make([]complex64, n)
		sbrHFRow(got, x0, x1, x2, a0, a1)
		sbrHFRowGo(want, x0, x1, x2, a0, a1)
		check("hf row", n, got, want)

		g, q := fv(n), fv(n)
		sbrGainRow(got, x0, g, q, x1)
		sbrGainRowGo(want, x0, g, q, x1)
		check("gain row", n, got, want)
	}
}

func TestPSAllpassKernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(17, 18))
	cv := func(n int) []complex64 {
		v := make([]complex64, n)
		for i := range v {
			v[i] = complex(float32(rng.Float64()*2-1), float32(rng.Float64()*2-1))
		}
		return v
	}
	fv := func(n int) []float32 {
		v := make([]float32, n)
		for i := range v {
			v[i] = float32(rng.Float64())
		}
		return v
	}
	check := func(name string, n int, got, want []complex64) {
		for i := range want {
			d := complex128(got[i] - want[i])
			e := math.Hypot(real(d), imag(d))
			if runtime.GOARCH == "amd64" && e != 0 || e > 1e-5 {
				t.Fatalf("%s n=%d index %d: %v, want %v", name, n, i, got[i], want[i])
			}
		}
	}

	c, a := cv(4*psAllpass34), fv(3*psAllpass34)
	for n := 1; n <= psAllpass34; n++ {
		x, r := cv(n), fv(n)
		var st, ref [4][]complex64
		for i := range st {
			st[i] = cv(n)
			ref[i] = slices.Clone(st[i])
		}
		got, want := make([]complex64, n), make([]complex64, n)
		psAllpassRow(got, x, st[0], st[1], st[2], st[3], c, a, r)
		psAllpassRowGo(want, x, ref[0], ref[1], ref[2], ref[3], c, a, r)
		check("d", n, got, want)
		for i := range st {
			check(fmt.Sprintf("state %d", i), n, st[i], ref[i])
		}
	}
}

func TestPSHybridKernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(19, 20))
	cv := func(n int) []complex64 {
		v := make([]complex64, n)
		for i := range v {
			v[i] = complex(float32(rng.Float64()*2-1), float32(rng.Float64()*2-1))
		}
		return v
	}

	var flt [13]complex64
	copy(flt[:], cv(13))
	for n := 1; n <= sbrMaxSlots; n++ {
		buf := cv(n + 12)
		got, want := make([]complex64, n), make([]complex64, n)
		psHybridFIR(got, buf, &flt)
		psHybridFIRGo(want, buf, &flt)
		for i := range want {
			d := complex128(got[i] - want[i])
			e := math.Hypot(real(d), imag(d))
			if runtime.GOARCH == "amd64" && e != 0 || e > 1e-5 {
				t.Fatalf("n=%d index %d: %v, want %v", n, i, got[i], want[i])
			}
		}
	}
}

func TestPSMixKernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(21, 22))
	cv := func(n int) []complex64 {
		v := make([]complex64, n)
		for i := range v {
			v[i] = complex(float32(rng.Float64()*2-1), float32(rng.Float64()*2-1))
		}
		return v
	}

	hf, hd := cv(4*psMaxHyb), cv(4*psMaxHyb)
	for n := 1; n <= psMaxHyb; n++ {
		s, d := cv(n), cv(n)
		tt := float32(rng.Float64())
		gl, gr := make([]complex64, n), make([]complex64, n)
		wl, wr := make([]complex64, n), make([]complex64, n)
		psMixRow(gl, gr, s, d, hf, hd, tt)
		psMixRowGo(wl, wr, s, d, hf, hd, tt)
		for i := range n {
			for _, p := range [][2]complex64{{gl[i], wl[i]}, {gr[i], wr[i]}} {
				e := complex128(p[0] - p[1])
				if v := math.Hypot(real(e), imag(e)); runtime.GOARCH == "amd64" && v != 0 || v > 1e-5 {
					t.Fatalf("n=%d index %d: %v, want %v", n, i, p[0], p[1])
				}
			}
		}
	}
}

func TestQMFTwiddleKernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(23, 24))
	tw := &qmfAnaTw
	exact := func(name string, got, want []float32) {
		for i := range want {
			if d := math.Abs(float64(got[i] - want[i])); runtime.GOARCH == "amd64" && d != 0 || d > 1e-5 {
				t.Fatalf("%s index %d: %v, want %v", name, i, got[i], want[i])
			}
		}
	}

	for range 100 {
		var u [64]float32
		for i := range u {
			u[i] = float32(rng.Float64()*2 - 1)
		}
		var gr, gi, wr, wi [32]float32
		qmfAnaPre(&gr, &gi, &u, tw)
		qmfAnaPreGo(&wr, &wi, &u, tw)
		exact("pre re", gr[:], wr[:])
		exact("pre im", gi[:], wi[:])

		var or, oi [32]float32
		for i := range or {
			or[i], oi[i] = float32(rng.Float64()*2-1), float32(rng.Float64()*2-1)
		}
		var got, want [32]complex64
		qmfAnaPost(&got, &or, &oi, tw)
		qmfAnaPostGo(&want, &or, &oi, tw)
		for i := range want {
			exact("post", []float32{real(got[i]), imag(got[i])}, []float32{real(want[i]), imag(want[i])})
		}

		var x [64]complex64
		var c, sn [64]float32
		for i := range x {
			x[i] = complex(float32(rng.Float64()*2-1), float32(rng.Float64()*2-1))
			c[i], sn[i] = float32(rng.Float64()*2-1), float32(rng.Float64()*2-1)
		}
		var sr, si, wsr, wsi [64]float32
		qmfSynPre(&sr, &si, &x)
		qmfSynPreGo(&wsr, &wsi, &x)
		exact("syn pre re", sr[:], wsr[:])
		exact("syn pre im", si[:], wsi[:])

		var v, wv [128]float32
		qmfSynPost(&v, &c, &sn)
		qmfSynPostGo(&wv, &c, &sn)
		exact("syn post", v[:], wv[:])
	}
}

func TestSBRCovKernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(25, 26))
	var xl [sbrCols][32]complex64
	for i := range xl {
		for k := range xl[i] {
			xl[i][k] = complex(float32(rng.Float64()*2-1), float32(rng.Float64()*2-1))
		}
	}

	for _, lf := range []int{30, 32} {
		for lo := range 32 {
			for hi := lo + 1; hi <= 32; hi++ {
				var got, want [8][32]float64
				sbrCov(&got, &xl, lo, hi, lf)
				sbrCovGo(&want, &xl, lo, hi, lf)
				for c := range want {
					for k := range want[c] {
						if d := math.Abs(got[c][k] - want[c][k]); runtime.GOARCH == "amd64" && d != 0 || d > 1e-9*math.Max(1, math.Abs(want[c][k])) {
							t.Fatalf("lf=%d lo=%d hi=%d cov[%d][%d]: %v, want %v", lf, lo, hi, c, k, got[c][k], want[c][k])
						}
					}
				}
			}
		}
	}
}

func TestSBRSmoothKernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(27, 28))
	fv := func(n int) []float32 {
		v := make([]float32, n)
		for i := range v {
			v[i] = float32(rng.Float64() * 4)
		}
		return v
	}

	for n := 1; n <= sbrMaxBands; n++ {
		r0, r1, r2, r3, r4 := fv(n), fv(n), fv(n), fv(n), fv(n)
		got, want := make([]float32, n), make([]float32, n)
		sbrSmoothRow(got, r0, r1, r2, r3, r4)
		sbrSmoothRowGo(want, r0, r1, r2, r3, r4)
		for i := range want {
			if d := math.Abs(float64(got[i] - want[i])); runtime.GOARCH == "amd64" && d != 0 || d > 1e-5 {
				t.Fatalf("n=%d index %d: %v, want %v", n, i, got[i], want[i])
			}
		}
	}
}

func TestExp2Tables(t *testing.T) {
	for x := -600; x <= 600; x++ {
		if got, want := exp2Quarter(x), float32(math.Exp2(float64(x)/4)); got != want {
			t.Fatalf("exp2Quarter(%d) = %v, want %v", x, got, want)
		}
		if got, want := exp2Half64(x), math.Exp2(float64(x)/2); got != want {
			t.Fatalf("exp2Half64(%d) = %v, want %v", x, got, want)
		}
	}
	for _, a := range []float64{1, 2} {
		step := int(2 / a)
		for e := -100; e <= 100; e++ {
			if exp2Half64(step*e+2) != math.Exp2(float64(e)/a+1) || exp2Half64(24-step*e) != math.Exp2((12*a-float64(e))/a) {
				t.Fatalf("coupled exponent mismatch at a=%v e=%d", a, e)
			}
		}
	}
}

func (t *imdct) transform(out, in []float32) {
	m := t.m
	h := m / 2
	u := make([]float32, m)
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

func TestWindowKernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(29, 30))
	fv := func(n int) []float32 {
		v := make([]float32, n)
		for i := range v {
			v[i] = float32(rng.Float64()*2 - 1)
		}
		return v
	}

	for n := 1; n <= 1024; n++ {
		a, s, w := fv(n), fv(n), fv(n)
		for _, k := range []struct {
			name     string
			asm, ref func(d, a, s, w []float32)
		}{{"add", winAdd, winAddGo}, {"sub", winSub, winSubGo}, {"subrev", winSubRev, winSubRevGo}} {
			got, want := make([]float32, n), make([]float32, n)
			k.asm(got, a, s, w)
			k.ref(want, a, s, w)
			for i := range want {
				if d := math.Abs(float64(got[i] - want[i])); runtime.GOARCH == "amd64" && d != 0 || d > 1e-6 {
					t.Fatalf("%s n=%d index %d: %v, want %v", k.name, n, i, got[i], want[i])
				}
			}
		}
	}
}

func TestInterleaveKernels(t *testing.T) {
	rng := rand.New(rand.NewPCG(31, 32))
	for n := 1; n <= 2048; n++ {
		a, b := make([]float32, n), make([]float32, n)
		for i := range a {
			a[i], b[i] = float32(rng.Float64()), float32(rng.Float64())
		}
		got, want := make([]float32, 2*n), make([]float32, 2*n)
		interleave2(got, a, b)
		interleave2Go(want, a, b)
		if !slices.Equal(got, want) {
			t.Fatalf("n=%d: interleave differs", n)
		}
	}
}

func BenchmarkFFT(b *testing.B) {
	for _, n := range []int{32, 64, 256, 512} {
		b.Run(fmt.Sprint(n), func(b *testing.B) {
			f := newFFT(n)
			r0, i0 := make([]float32, n), make([]float32, n)
			for i := range r0 {
				r0[i], i0[i] = float32(i%7)-3, float32(i%5)-2
			}
			re, im := make([]float32, n), make([]float32, n)
			for range b.N {
				copy(re, r0)
				copy(im, i0)
				f.inverse(re, im)
			}
		})
	}
}

func TestFFT32Kernel(t *testing.T) {
	if fft32 == nil {
		t.Skip("no fft32 kernel")
	}
	rng := rand.New(rand.NewPCG(33, 34))
	f := newFFT(32)
	for range 200 {
		re, im := make([]float32, 32), make([]float32, 32)
		for i := range re {
			re[i], im[i] = float32(rng.Float64()*2-1), float32(rng.Float64()*2-1)
		}
		gr, gi := f.inverse(slices.Clone(re), slices.Clone(im))
		gr, gi = slices.Clone(gr), slices.Clone(gi)

		xr, xi, yr, yi := re, im, make([]float32, 32), make([]float32, 32)
		for _, st := range f.stages {
			if st.radix == 2 {
				fftRadix2Go(xr, xi, yr, yi, st.w, st.s, st.m)
			} else {
				fftRadix4Go(xr, xi, yr, yi, st.w, st.s, st.m)
			}
			xr, xi, yr, yi = yr, yi, xr, xi
		}
		for i := range 32 {
			for _, p := range [][2]float32{{gr[i], xr[i]}, {gi[i], xi[i]}} {
				if d := math.Abs(float64(p[0] - p[1])); runtime.GOARCH == "amd64" && d != 0 || d > 1e-5 {
					t.Fatalf("index %d: %v, want %v", i, p[0], p[1])
				}
			}
		}
	}
}

func TestConcurrentDecoders(t *testing.T) {
	names := []string{"he_44100", "hev2_44100", "he_mono_32000", "lc_44100"}
	want := make([][]float32, len(names))
	data := make([][]byte, len(names))
	for i, name := range names {
		var err error
		if data[i], err = os.ReadFile("testdata/" + name + ".aac"); err != nil {
			t.Fatal(err)
		}
		if want[i], _, err = decodeADTS(t, data[i]); err != nil {
			t.Fatal(err)
		}
	}

	errs := make(chan error, 4*len(names))
	for range 4 {
		for i := range names {
			go func() {
				got, _, err := decodeADTS(t, data[i])
				if err == nil && !slices.Equal(got, want[i]) {
					err = fmt.Errorf("%s: concurrent decode differs", names[i])
				}
				errs <- err
			}()
		}
	}
	for range 4 * len(names) {
		if err := <-errs; err != nil {
			t.Error(err)
		}
	}
}

func TestNewDecoderConfig(t *testing.T) {
	data, err := os.ReadFile("testdata/lc_44100.aac")
	if err != nil {
		t.Fatal(err)
	}
	want, _, err := decodeADTS(t, data)
	if err != nil {
		t.Fatal(err)
	}

	dec, err := NewDecoder(Config{ObjectType: 2, SampleRate: 44100, ChannelConfig: 2, Channels: 1, FrameLength: 1024})
	if err != nil {
		t.Fatal(err)
	}
	var got []float32
	for len(data) > 0 {
		h, err := ParseADTS(data)
		if err != nil {
			t.Fatal(err)
		}
		if got, err = dec.DecodeADTS(got, data[:h.FrameLength]); err != nil {
			t.Fatal(err)
		}
		data = data[h.FrameLength:]
	}
	if !slices.Equal(got, want) || dec.Config().Channels != 2 {
		t.Fatalf("hand-built config: %d samples, %d channels", len(got), dec.Config().Channels)
	}

	for _, tc := range []struct {
		c    Config
		want error
	}{
		{Config{ObjectType: 2, SampleRate: 0, ChannelConfig: 2, FrameLength: 1024}, ErrInvalid},
		{Config{ObjectType: 2, SampleRate: 44100, ChannelConfig: -1, FrameLength: 1024}, ErrInvalid},
		{Config{ObjectType: 1, SampleRate: 44100, ChannelConfig: 2, FrameLength: 1024}, ErrUnsupported},
		{Config{ObjectType: 2, SampleRate: 44100, ChannelConfig: 8, FrameLength: 1024}, ErrUnsupported},
		{Config{ObjectType: 2, SampleRate: 44100, ChannelConfig: 2, FrameLength: 512}, ErrUnsupported},
		{Config{ObjectType: 2, SampleRate: 44100, ChannelConfig: 2, FrameLength: 1024, PS: true}, ErrUnsupported},
	} {
		if _, err := NewDecoder(tc.c); !errors.Is(err, tc.want) {
			t.Errorf("%+v: %v, want %v", tc.c, err, tc.want)
		}
	}
}
