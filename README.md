## aac
[![Status](https://github.com/gen2brain/aac/actions/workflows/test.yml/badge.svg)](https://github.com/gen2brain/aac/actions)
[![Go Reference](https://pkg.go.dev/badge/github.com/gen2brain/aac.svg)](https://pkg.go.dev/github.com/gen2brain/aac)

[AAC](https://en.wikipedia.org/wiki/Advanced_Audio_Coding) audio decoder in pure Go. No CGo, no
dependencies.

### Decoding

From a file or a stream (ADTS):

```go
r, err := aac.NewReader(f)

buf := make([]float32, 4096)
for {
    n, err := r.Read(buf)
    ...
}
```

`r.Config()` gives the output rate and channels and `r.Length()` the length in samples per
channel. With an `io.ReadSeeker`, `r.Seek` seeks to a sample.

From MP4 or Matroska, with the AudioSpecificConfig of the track and one access unit at a time:

```go
cfg, err := aac.ParseConfig(asc)
dec, err := aac.NewDecoder(cfg)

var pcm []float32
for _, au := range packets {
    pcm, err = dec.Decode(pcm[:0], au)
    ...
}
```

From ADTS, a frame at a time:

```go
h, err := aac.ParseADTS(data)
dec, err := aac.NewDecoder(h.Config)

var pcm []float32
pcm, err = dec.DecodeADTS(pcm[:0], data)
data = data[h.FrameLength:]
```

ADTS signals HE-AAC implicitly, so `dec.Config()` gives the output rate and channels after the
first frame.

Samples are float32 in [-1, 1], interleaved, in WAVE channel order.

### Supported

AAC-LC, HE-AAC (SBR, including downsampled SBR) and HE-AAC v2 (parametric stereo) at every
sampling rate, 1024 and 960 sample frames, 1 to 8 channels (channel configurations 1-7, 11, 12,
14 and program config elements),
M/S and intensity stereo, PNS, TNS, pulse data, coupling channels, ADTS with CRC and multiple raw
data blocks (the CRC is not checked). It passes the ISO/IEC 14496-26 AAC-LC conformance streams.

Mono HE-AAC streams decode to two channels, since parametric stereo may start at any frame.

### Performance

Assembly kernels cover amd64 (AVX2), arm64 (NEON, Go 1.27 and later) and riscv64 (RVV, with
`GORISCV64=rva23u64`). The `noasm` build tag selects pure Go.

Decoding speed on one core, in multiples of realtime:

| Machine                         | LC stereo | LC 5.1 | HE-AAC | HE-AAC v2 |
|---------------------------------|----------:|-------:|-------:|----------:|
| Intel i5-7300U, AVX2            |      1989 |    636 |    821 |       703 |
| Intel i5-7300U, pure Go         |       859 |    278 |    263 |       242 |
| Intel i5-7300U, FFmpeg 9.1      |      1348 |    756 |    912 |       722 |
| Raspberry Pi 5, NEON            |      1233 |    382 |    444 |       376 |
| Raspberry Pi 5, FFmpeg 7.1      |      1051 |    425 |    398 |       373 |
| Banana Pi BPI-F3, RVV           |       215 |     67 |     85 |        69 |
| Banana Pi BPI-F3, FFmpeg 6.1    |        83 |     39 |     34 |        33 |

### License

MIT, in [LICENSE](LICENSE).
The Huffman codebooks and scalefactor band tables are generated from the data files of
[miniaac](https://buffering.party/software/miniaac/) (0BSD).
The SBR and PS tables (QMF prototype, Huffman codebooks, noise table, hybrid filters) are generated from
[oxideav-aac](https://github.com/OxideAV/oxideav-aac) (MIT) and carry its notice.

This software implements an AAC decoder. It gives you no special rights on the AAC patents. AAC,
HE-AAC and HE-AAC v2 are covered by patents licensed through Via LA and by other holders; if you
distribute or use this software you may need a license from them.
