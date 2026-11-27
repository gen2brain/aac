## aac
[![Status](https://github.com/gen2brain/aac/actions/workflows/test.yml/badge.svg)](https://github.com/gen2brain/aac/actions)
[![Go Reference](https://pkg.go.dev/badge/github.com/gen2brain/aac.svg)](https://pkg.go.dev/github.com/gen2brain/aac)

[AAC](https://en.wikipedia.org/wiki/Advanced_Audio_Coding) audio decoder in pure Go. No CGo, no
dependencies.

### Decoding

From MP4 or Matroska, with the AudioSpecificConfig of the track and one access unit at a time:

```go
cfg, err := aac.ParseConfig(asc)
dec, err := aac.NewDecoder(cfg)

for _, au := range packets {
    pcm, err = dec.Decode(pcm[:0], au)
    ...
}
```

From ADTS, a frame at a time:

```go
h, err := aac.ParseADTS(data)
dec, err := aac.NewDecoder(h.Config)
pcm, err = dec.DecodeADTS(pcm[:0], data[:h.FrameLength])
```

Samples are float32 in [-1, 1], interleaved, in WAVE channel order.

### Supported

AAC-LC, HE-AAC (SBR, including downsampled SBR) and HE-AAC v2 (parametric stereo) at every
sampling rate, 1024 and 960 sample frames, 1 to 8 channels (channel configurations 1-7, 11, 12,
14 and program config elements),
M/S and intensity stereo, PNS, TNS, pulse data, coupling channels, ADTS with CRC and multiple raw
data blocks. It passes the ISO/IEC 14496-26 AAC-LC conformance streams.

Mono HE-AAC streams decode to two channels, since parametric stereo may start at any frame.

### Credits

The Huffman codebooks and scalefactor band tables are generated from the data files of
[miniaac](https://buffering.party/software/miniaac/) (0BSD).
The SBR and PS tables (QMF prototype, Huffman codebooks, noise table, hybrid filters) are generated from
[oxideav-aac](https://github.com/OxideAV/oxideav-aac) (MIT, Copyright (c) 2026 Karpelès Lab Inc.).
