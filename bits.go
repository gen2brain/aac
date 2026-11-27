package aac

import "encoding/binary"

type bitReader struct {
	data  []byte
	off   int
	cache uint64
	n     uint
}

func (b *bitReader) init(data []byte) {
	*b = bitReader{data: data}
}

func (b *bitReader) refill() {
	if b.off+8 <= len(b.data) {
		v := binary.BigEndian.Uint64(b.data[b.off:])
		b.cache |= v >> b.n
		k := (63 - b.n) >> 3
		b.off += int(k)
		b.n += k << 3

		return
	}

	for b.n <= 56 {
		var v byte
		if b.off < len(b.data) {
			v = b.data[b.off]
		}
		b.off++
		b.cache |= uint64(v) << (56 - b.n)
		b.n += 8
	}
}

func (b *bitReader) peek(n uint) uint32 {
	if b.n < n {
		b.refill()
	}

	return uint32(b.cache >> (64 - n))
}

func (b *bitReader) skip(n uint) {
	b.cache <<= n
	b.n -= n
}

func (b *bitReader) read(n uint) uint32 {
	v := b.peek(n)
	b.skip(n)

	return v
}

func (b *bitReader) bit() bool {
	return b.read(1) != 0
}

func (b *bitReader) pos() int {
	return b.off*8 - int(b.n)
}

func (b *bitReader) left() int {
	return len(b.data)*8 - b.pos()
}

func (b *bitReader) overrun() bool {
	return b.pos() > len(b.data)*8
}

func (b *bitReader) skipBits(n int) {
	if n <= int(b.n) {
		b.skip(uint(n))

		return
	}

	p := b.pos() + n
	b.off, b.cache, b.n = p>>3, 0, 0
	b.read(uint(p & 7))
}

func (b *bitReader) align(start int) {
	if r := (b.pos() - start) & 7; r != 0 {
		b.read(uint(8 - r))
	}
}
