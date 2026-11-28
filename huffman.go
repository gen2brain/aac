package aac

import "sync"

const (
	zeroHCB       = 0
	escHCB        = 11
	noiseHCB      = 13
	intensityHCB2 = 14
	intensityHCB  = 15
)

type huffTable struct {
	bits  uint
	prim  uint
	table []uint32
}

const huffSub = 1 << 5

type specTable struct {
	bits  uint
	prim  uint
	table []uint32
}

var (
	huffOnce   sync.Once
	huffTables [12]huffTable
	specTables [12]specTable
)

var cbLav = [12]int{0, 1, 1, 2, 2, 4, 4, 7, 7, 12, 12, 16}

func buildHuff(lens []uint8, codes []uint32) huffTable {
	var maxLen uint
	for _, l := range lens {
		maxLen = max(maxLen, uint(l))
	}

	prim := min(maxLen, 10)
	t := huffTable{bits: maxLen, prim: prim, table: make([]uint32, 1<<prim)}
	sub := maxLen - prim

	for s, l8 := range lens {
		l, c := uint(l8), codes[s]
		e := uint32(s)<<8 | uint32(l)

		if l <= prim {
			base := c << (prim - l)
			for j := range uint32(1) << (prim - l) {
				t.table[base|j] = e
			}

			continue
		}

		p := c >> (l - prim)
		if t.table[p]&huffSub == 0 {
			t.table[p] = uint32(len(t.table))<<8 | huffSub
			t.table = append(t.table, make([]uint32, 1<<sub)...)
		}

		off := t.table[p] >> 8
		rest := c & (1<<(l-prim) - 1)
		base := rest << (maxLen - l)
		for j := range uint32(1) << (maxLen - l) {
			t.table[off+base|j] = e
		}
	}

	return t
}

func initHuff() {
	huffOnce.Do(func() {
		for i := range codebooks {
			huffTables[i] = buildHuff(codebooks[i].lens, codebooks[i].codes)
		}

		for cb := 1; cb < 12; cb++ {
			lav := cbLav[cb]
			signed := cb <= 2 || cb == 5 || cb == 6
			mod, off := lav+1, 0
			if signed {
				mod, off = 2*lav+1, lav
			}

			dim := 2
			if cb <= 4 {
				dim = 4
			}

			n := len(codebooks[cb].lens)
			vals := make([]uint32, n)
			for idx := range n {
				var packed uint32
				v := idx
				for d := dim - 1; d >= 0; d-- {
					q := v%mod - off
					v /= mod
					packed |= uint32(q&0xff) << (8 * d)
				}
				vals[idx] = packed
			}
			width := uint32(6)
			if dim == 4 {
				width = 3
			}

			h := &huffTables[cb]
			st := specTable{bits: h.bits, prim: h.prim, table: make([]uint32, len(h.table))}
			for i, e := range h.table {
				if e&huffSub != 0 || e&0x1f == 0 {
					st.table[i] = e
					continue
				}

				packed := vals[e>>8]
				var nz, sh, fields uint32
				for d := range dim {
					q := uint32(int8(packed >> (8 * d)))
					fields |= (q & (1<<width - 1)) << (width * uint32(d))
					if !signed && q != 0 {
						nz++
					}
				}
				if !signed {
					r := uint32(0)
					for d := range dim {
						if int8(packed>>(8*d)) != 0 {
							sh |= (nz - 1 - r) << (2 * d)
							r++
						}
					}
				}
				st.table[i] = fields<<17 | sh<<9 | nz<<6 | (e&0x1f + nz)
			}
			specTables[cb] = st
		}
	})
}

func (b *bitReader) specSigns(t *specTable) (uint32, int32) {
	if b.n < 32 {
		b.refill()
	}
	v := uint32(b.cache >> (64 - t.bits))
	e := t.table[v>>(t.bits-t.prim)]
	if e&huffSub != 0 {
		e = t.table[e>>8+v&(1<<(t.bits-t.prim)-1)]
	}
	l := uint(e & 0x1f)
	signs := int32(b.cache>>(64-l)) & (1<<(e>>6&7) - 1)
	b.cache <<= l
	b.n -= l

	return e, signs
}

func (b *bitReader) huff(t *huffTable) (int, bool) {
	v := b.peek(t.bits)
	e := t.table[v>>(t.bits-t.prim)]
	if e&huffSub != 0 {
		e = t.table[e>>8+v&(1<<(t.bits-t.prim)-1)]
	}

	l := uint(e & 0x1f)
	if l == 0 {
		return 0, false
	}
	b.skip(l)

	return int(e >> 8), true
}
