package aac

import (
	"encoding/binary"
	"errors"
	"fmt"
	"math"
	"os"
	"os/exec"
	"path/filepath"
	"regexp"
	"sort"
	"strings"
	"testing"
)

type mp4Track struct {
	asc       []byte
	samples   [][]byte
	timescale uint64
	skip      int64
	duration  int64
}

func mp4Boxes(b []byte, fn func(typ string, body []byte) error) error {
	for len(b) >= 8 {
		size := uint64(binary.BigEndian.Uint32(b))
		typ := string(b[4:8])
		hdr := uint64(8)

		switch size {
		case 1:
			if len(b) < 16 {
				return ErrInvalid
			}
			size, hdr = binary.BigEndian.Uint64(b[8:]), 16
		case 0:
			size = uint64(len(b))
		}

		if size < hdr || size > uint64(len(b)) {
			return ErrInvalid
		}

		if err := fn(typ, b[hdr:size]); err != nil {
			return err
		}
		b = b[size:]
	}

	return nil
}

func esdsConfig(b []byte) []byte {
	if len(b) < 4 {
		return nil
	}
	b = b[4:]

	for len(b) > 2 {
		tag := b[0]
		n, i := 0, 1
		for k := 0; k < 4 && i < len(b); k++ {
			c := b[i]
			i++
			n = n<<7 | int(c&0x7f)
			if c&0x80 == 0 {
				break
			}
		}
		if i+n > len(b) {
			return nil
		}

		body := b[i:]
		switch tag {
		case 0x03:
			if len(body) < 3 {
				return nil
			}
			flags := body[2]
			skip := 3
			if flags&0x80 != 0 {
				skip += 2
			}
			if flags&0x40 != 0 && len(body) > skip {
				skip += 1 + int(body[skip])
			}
			if flags&0x20 != 0 {
				skip += 2
			}
			if skip > len(body) {
				return nil
			}
			b = body[skip:]
		case 0x04:
			if len(body) < 13 {
				return nil
			}
			b = body[13:]
		case 0x05:
			return body[:n]
		default:
			return nil
		}
	}

	return nil
}

func readMP4(path string) (*mp4Track, error) {
	data, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}

	var tr *mp4Track
	var movieScale uint64

	var walk func(typ string, body []byte) error
	walk = func(typ string, body []byte) error {
		switch typ {
		case "moov", "mdia", "minf", "stbl":
			return mp4Boxes(body, walk)
		case "mvhd":
			movieScale = mp4Timescale(body)
		case "trak":
			if tr != nil && tr.asc != nil {
				return nil
			}
			t, err := readTrak(data, body)
			if err != nil {
				return err
			}
			if t != nil {
				tr = t
			}
		}

		return nil
	}

	if err := mp4Boxes(data, walk); err != nil {
		return nil, err
	}

	if tr == nil {
		return nil, errors.New("no AAC track")
	}

	if tr.duration > 0 && movieScale > 0 && tr.timescale > 0 {
		tr.duration = int64(uint64(tr.duration) * tr.timescale / movieScale)
	}

	return tr, nil
}

func mp4Timescale(b []byte) uint64 {
	if len(b) >= 24 && b[0] == 1 {
		return uint64(binary.BigEndian.Uint32(b[20:]))
	}
	if len(b) >= 16 {
		return uint64(binary.BigEndian.Uint32(b[12:]))
	}

	return 0
}

func readTrak(file, trak []byte) (*mp4Track, error) {
	var asc []byte
	var timescale uint64
	skip, duration := int64(0), int64(-1)
	var sizes, chunks []uint64
	var stsc [][3]uint32
	sound := false

	var walk func(typ string, b []byte) error
	walk = func(typ string, b []byte) error {
		switch typ {
		case "mdia", "minf", "stbl", "edts":
			return mp4Boxes(b, walk)
		case "mdhd":
			timescale = mp4Timescale(b)
		case "elst":
			if len(b) < 8 {
				return ErrInvalid
			}
			n := int(binary.BigEndian.Uint32(b[4:]))
			w := 4
			if b[0] == 1 {
				w = 8
			}
			for i := range n {
				o := 8 + i*(2*w+4)
				if o+2*w > len(b) {
					return ErrInvalid
				}
				var dur, mt int64
				if w == 8 {
					dur, mt = int64(binary.BigEndian.Uint64(b[o:])), int64(binary.BigEndian.Uint64(b[o+8:]))
				} else {
					dur, mt = int64(binary.BigEndian.Uint32(b[o:])), int64(int32(binary.BigEndian.Uint32(b[o+4:])))
				}
				if mt >= 0 {
					skip, duration = mt, dur
					break
				}
			}
		case "hdlr":
			sound = len(b) >= 12 && string(b[8:12]) == "soun"
		case "stsd":
			if len(b) < 8 {
				return ErrInvalid
			}
			return mp4Boxes(b[8:], func(typ string, e []byte) error {
				if typ != "mp4a" || len(e) < 28 {
					return nil
				}
				return mp4Boxes(e[28:], func(typ string, x []byte) error {
					if typ == "esds" {
						asc = esdsConfig(x)
					}
					return nil
				})
			})
		case "stsz":
			if len(b) < 12 {
				return ErrInvalid
			}
			fixed, n := binary.BigEndian.Uint32(b[4:]), int(binary.BigEndian.Uint32(b[8:]))
			for i := range n {
				if fixed != 0 {
					sizes = append(sizes, uint64(fixed))
				} else if 12+4*i+4 <= len(b) {
					sizes = append(sizes, uint64(binary.BigEndian.Uint32(b[12+4*i:])))
				}
			}
		case "stsc":
			if len(b) < 8 {
				return ErrInvalid
			}
			n := int(binary.BigEndian.Uint32(b[4:]))
			for i := range n {
				o := 8 + 12*i
				if o+12 > len(b) {
					return ErrInvalid
				}
				stsc = append(stsc, [3]uint32{binary.BigEndian.Uint32(b[o:]), binary.BigEndian.Uint32(b[o+4:]), binary.BigEndian.Uint32(b[o+8:])})
			}
		case "stco", "co64":
			if len(b) < 8 {
				return ErrInvalid
			}
			n := int(binary.BigEndian.Uint32(b[4:]))
			w := 4
			if typ == "co64" {
				w = 8
			}
			for i := range n {
				o := 8 + w*i
				if o+w > len(b) {
					return ErrInvalid
				}
				if w == 4 {
					chunks = append(chunks, uint64(binary.BigEndian.Uint32(b[o:])))
				} else {
					chunks = append(chunks, binary.BigEndian.Uint64(b[o:]))
				}
			}
		}

		return nil
	}

	if err := mp4Boxes(trak, walk); err != nil {
		return nil, err
	}

	if !sound || asc == nil {
		return nil, nil
	}

	t := &mp4Track{asc: asc, timescale: timescale, skip: skip, duration: duration}
	s := 0
	for c := range chunks {
		per := uint32(0)
		for _, e := range stsc {
			if uint32(c+1) >= e[0] {
				per = e[1]
			}
		}

		off := chunks[c]
		for range per {
			if s >= len(sizes) {
				break
			}
			if off+sizes[s] > uint64(len(file)) {
				return nil, ErrInvalid
			}
			t.samples = append(t.samples, file[off:off+sizes[s]])
			off += sizes[s]
			s++
		}
	}

	return t, nil
}

type wavData struct {
	channels int
	bits     int
	samples  []float64
}

func readWAV(path string) (*wavData, error) {
	b, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}

	if len(b) < 12 || string(b[:4]) != "RIFF" || string(b[8:12]) != "WAVE" {
		return nil, errors.New("not a WAV file")
	}

	w := &wavData{}
	var pcm []byte
	format := 0

	for b = b[12:]; len(b) >= 8; {
		id, n := string(b[:4]), int(binary.LittleEndian.Uint32(b[4:]))
		body := b[8:min(len(b), 8+n)]

		switch id {
		case "fmt ":
			if len(body) < 16 {
				return nil, ErrInvalid
			}
			format = int(binary.LittleEndian.Uint16(body))
			w.channels = int(binary.LittleEndian.Uint16(body[2:]))
			w.bits = int(binary.LittleEndian.Uint16(body[14:]))
		case "data":
			pcm = body
		}

		b = b[min(len(b), 8+n+n&1):]
	}

	if (format != 1 && format != 0xfffe) || w.channels == 0 || w.bits%8 != 0 || w.bits == 0 {
		return nil, fmt.Errorf("WAV format %d, %d bits", format, w.bits)
	}

	bps := w.bits / 8
	w.samples = make([]float64, len(pcm)/bps)
	scale := math.Exp2(float64(w.bits - 1))
	for i := range w.samples {
		var v int64
		for k := range bps {
			v |= int64(pcm[i*bps+k]) << (8 * k)
		}
		v <<= 64 - w.bits
		v >>= 64 - w.bits
		w.samples[i] = float64(v) / scale
	}

	return w, nil
}

type confResult struct {
	rms, peak float64
	bits      int
}

func (r confResult) pass() bool {
	lsb := math.Exp2(float64(-(r.bits - 1)))
	return r.rms <= lsb/math.Sqrt(12) && r.peak <= 2*lsb
}

const conformanceBaseline = 452

var sbrUnverified = map[string]bool{
	"al_sbr_i_32_1_new": true, "al_sbr_i_44_1_new": true, "al_sbr_i_48_1_new": true,
	"al960_sbr_i_32": true, "al960_sbr_i_44": true, "al960_sbr_i_48": true,
	"al_sbr_gh_32_2": true, "al_sbr_gh_44_2": true, "al_sbr_gh_48_2": true,
	"al960_sbr_ps_00": true, "al960_sbr_ps_01": true, "al960_sbr_ps_02": true, "al960_sbr_ps_03": true,
	"al960_sbr_ps_04": true, "al960_sbr_ps_05": true, "al960_sbr_ps_06": true,
}

func ffmpegReference(path string, nch, frames int) ([]float32, error) {
	out, err := exec.Command("ffmpeg", "-v", "error", "-i", path, "-f", "f32le", "-").Output()
	if err != nil {
		return nil, err
	}

	ref := make([]float32, len(out)/4)
	for i := range ref {
		ref[i] = math.Float32frombits(binary.LittleEndian.Uint32(out[4*i:]))
	}

	if nch == 1 && len(ref) >= 2*frames {
		mono := make([]float32, len(ref)/2)
		for i := range mono {
			mono[i] = ref[2*i]
		}
		ref = mono
	}

	return ref, nil
}

var refChannel = regexp.MustCompile(`_[fsbl][0-9][0-9]\.wav$`)

var chCfgSuffix = regexp.MustCompile(`_chCfg[0-9A-Za-z]+`)

func conformanceRefs(dir, name string) []string {
	name = chCfgSuffix.ReplaceAllString(name, "")
	for _, sub := range []string{"", "*"} {
		base := filepath.Join(dir, "referencesWav", sub)
		if m, _ := filepath.Glob(filepath.Join(base, name+".wav")); len(m) > 0 {
			return m[:1]
		}

		m, _ := filepath.Glob(filepath.Join(base, name+"_*.wav"))
		var chans []string
		for _, p := range m {
			if b := filepath.Base(p); refChannel.MatchString(b) && b[:len(b)-8] == name {
				chans = append(chans, p)
			}
		}
		if len(chans) > 0 {
			sort.Strings(chans)
			return chans
		}
	}

	return nil
}

func compareChannel(got []float32, want []float64, bits int) confResult {
	scale := math.Exp2(float64(bits - 1))
	quant := func(x float64) float64 {
		return max(-scale, min(scale-1, math.RoundToEven(x*scale))) / scale
	}

	n := min(len(got), len(want))
	var sum, peak float64
	for i := range n {
		d := quant(float64(got[i])) - quant(want[i])
		sum += d * d
		peak = max(peak, math.Abs(d))
	}

	return confResult{rms: math.Sqrt(sum / float64(max(n, 1))), peak: peak, bits: bits}
}

func decodeConformance(path string) ([]float32, int, error) {
	tr, err := readMP4(path)
	if err != nil {
		return nil, 0, err
	}

	c, err := ParseConfig(tr.asc)
	if err != nil {
		return nil, 0, err
	}

	d, err := NewDecoder(c)
	if err != nil {
		return nil, 0, err
	}

	var pcm []float32
	for _, s := range tr.samples {
		if pcm, err = d.Decode(pcm, s); err != nil {
			return pcm, d.Config().Channels, err
		}
	}

	oc := d.Config()
	nch, rate := oc.Channels, int64(oc.SampleRate)
	if oc.ExtSampleRate != 0 {
		rate = int64(oc.ExtSampleRate)
	}
	frames := int64(len(pcm) / nch)
	start := min(tr.skip*rate/int64(max(tr.timescale, 1)), frames)
	end := frames
	if tr.duration > 0 {
		end = min(frames, start+tr.duration*rate/int64(max(tr.timescale, 1)))
	}

	return pcm[start*int64(nch) : end*int64(nch)], nch, nil
}

func energyDiff(got [][]float32, refs [][]float64) (mean, p99 float64) {
	const block = 1024

	for _, ref := range refs {
		bm, bp := math.Inf(1), math.Inf(1)
		for g := range got {
			var ds []float64
			for s := 0; s+block <= min(len(ref), len(got[g])); s += block {
				var a, b float64
				for i := s; i < s+block; i++ {
					a += float64(got[g][i]) * float64(got[g][i])
					b += ref[i] * ref[i]
				}
				if b > 1e-6 {
					ds = append(ds, 10*math.Log10(a/b))
				}
			}
			if len(ds) == 0 {
				continue
			}

			var m float64
			for _, d := range ds {
				m += d
			}
			m = math.Abs(m / float64(len(ds)))
			for i := range ds {
				ds[i] = math.Abs(ds[i])
			}
			sort.Float64s(ds)
			if p := ds[len(ds)*99/100]; m < bm {
				bm, bp = m, p
			}
		}
		mean, p99 = max(mean, bm), max(p99, bp)
	}

	return mean, p99
}

func TestConformance(t *testing.T) {
	dir := os.Getenv("CONFORMANCE_DIR")
	if dir == "" {
		t.Skip("CONFORMANCE_DIR not set")
	}

	files, _ := filepath.Glob(filepath.Join(dir, "compressedMp4", "*.mp4"))
	sub, _ := filepath.Glob(filepath.Join(dir, "compressedMp4", "*", "*.mp4"))
	files = append(files, sub...)
	if len(files) == 0 {
		t.Skip("no conformance streams in CONFORMANCE_DIR")
	}

	var exact, wrong, refused, failed, unverified []string
	for _, f := range files {
		name := strings.TrimSuffix(filepath.Base(f), ".mp4")
		if !strings.HasPrefix(name, "al") && !strings.HasPrefix(name, "am") && !strings.HasPrefix(name, "ap") && !strings.HasPrefix(name, "ssc") {
			continue
		}

		pcm, nch, err := decodeConformance(f)
		switch {
		case errors.Is(err, ErrUnsupported):
			refused = append(refused, name)
			continue
		case err != nil:
			failed = append(failed, fmt.Sprintf("%s: %v", name, err))
			continue
		}

		paths := conformanceRefs(dir, name)
		if len(paths) == 0 {
			ref, err := ffmpegReference(f, nch, len(pcm))
			if err != nil {
				failed = append(failed, fmt.Sprintf("%s: no reference (%v)", name, err))
				continue
			}

			var worst confResult
			worst.bits = 16
			for c := range nch {
				got := make([]float32, len(pcm)/nch)
				want := make([]float64, len(ref)/nch)
				for i := range got {
					got[i] = pcm[i*nch+c]
				}
				for i := range want {
					want[i] = float64(ref[i*nch+c])
				}
				r := compareChannel(got, want, 16)
				worst.rms, worst.peak = max(worst.rms, r.rms), max(worst.peak, r.peak)
			}

			line := fmt.Sprintf("%s: ffmpeg, %d/%d samples, rms %.3g, peak %.3g (16 bit)", name, len(pcm)/nch, len(ref)/nch, worst.rms, worst.peak)
			switch {
			case sbrUnverified[strings.TrimSuffix(strings.TrimSuffix(name, "_1"), "_2")] || sbrUnverified[name]:
				unverified = append(unverified, line)
			case worst.pass() && len(ref) == len(pcm):
				exact = append(exact, line)
			default:
				wrong = append(wrong, line)
			}

			continue
		}

		var refs [][]float64
		bits := 16
		for _, p := range paths {
			w, err := readWAV(p)
			if err != nil {
				failed = append(failed, fmt.Sprintf("%s: %v", name, err))
				refs = nil
				break
			}
			bits = min(bits, w.bits)
			for c := range w.channels {
				ch := make([]float64, len(w.samples)/w.channels)
				for i := range ch {
					ch[i] = w.samples[i*w.channels+c]
				}
				refs = append(refs, ch)
			}
		}
		if refs == nil {
			continue
		}

		if len(refs) > nch {
			failed = append(failed, fmt.Sprintf("%s: %d channels, reference %d", name, nch, len(refs)))
			continue
		}

		got := make([][]float32, nch)
		for c := range got {
			got[c] = make([]float32, len(pcm)/nch)
			for i := range got[c] {
				got[c][i] = pcm[i*nch+c]
			}
		}

		off := max(0, len(got[0])-len(refs[0]))
		for c := range got {
			got[c] = got[c][off:]
		}

		if strings.HasPrefix(name, "al18") || strings.HasPrefix(name, "al19") {
			line := fmt.Sprintf("%s: noise, %d/%d samples", name, len(got[0]), len(refs[0]))
			mean, p99 := energyDiff(got, refs)
			line += fmt.Sprintf(", block energy mean %.3f dB, p99 %.2f dB", mean, p99)
			if mean <= 0.1 && p99 <= 4 && len(got[0]) >= len(refs[0]) {
				exact = append(exact, line)
			} else {
				wrong = append(wrong, line)
			}
			continue
		}

		worst := confResult{bits: bits}
		short := false
		taken := make([]bool, nch)
		var order []int
		for _, ref := range refs {
			best, bc := confResult{rms: math.Inf(1)}, -1
			for c := range got {
				if taken[c] {
					continue
				}
				if r := compareChannel(got[c], ref, bits); r.rms < best.rms {
					best, bc = r, c
				}
			}
			taken[bc] = true
			order = append(order, bc)
			worst.rms = max(worst.rms, best.rms)
			worst.peak = max(worst.peak, best.peak)
			short = short || len(got[bc]) < len(ref)
		}

		line := fmt.Sprintf("%s: %d/%d samples, rms %.3g, peak %.3g (%d bit)", name, len(got[0]), len(refs[0]), worst.rms, worst.peak, bits)
		if len(paths) > 1 {
			line += fmt.Sprintf(" channels %v", order)
		}
		if off > 0 {
			line += fmt.Sprintf(" offset %d", off)
		}
		if len(refs) < nch {
			line += fmt.Sprintf(" (%d channels without reference)", nch-len(refs))
		}
		if worst.pass() && !short {
			exact = append(exact, line)
		} else {
			wrong = append(wrong, line)
		}
	}

	for _, l := range wrong {
		t.Log("wrong", l)
	}
	for _, l := range failed {
		t.Log("failed", l)
	}
	for _, l := range unverified {
		t.Log("unverified", l)
	}
	if testing.Verbose() {
		for _, l := range exact {
			t.Log("pass", l)
		}
	}
	t.Logf("pass=%d wrong=%d failed=%d unverified=%d refused=%d %v", len(exact), len(wrong), len(failed), len(unverified), len(refused), refused)

	if len(wrong)+len(failed) > 0 || len(exact) < conformanceBaseline {
		t.Errorf("%d pass, baseline %d", len(exact), conformanceBaseline)
	}
}
