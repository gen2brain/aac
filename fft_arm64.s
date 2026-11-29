//go:build arm64 && !noasm

#include "textflag.h"

#define FADD4(m, n, d) WORD $(0x4E20D400 | ((m) << 16) | ((n) << 5) | (d))
#define FSUB4(m, n, d) WORD $(0x4EA0D400 | ((m) << 16) | ((n) << 5) | (d))
#define FMUL4(m, n, d) WORD $(0x6E20DC00 | ((m) << 16) | ((n) << 5) | (d))
#define FADD2(m, n, d) WORD $(0x4E60D400 | ((m) << 16) | ((n) << 5) | (d))
#define FSUB2(m, n, d) WORD $(0x4EE0D400 | ((m) << 16) | ((n) << 5) | (d))
#define FMUL2(m, n, d) WORD $(0x6E60DC00 | ((m) << 16) | ((n) << 5) | (d))
#define FCVTL2(n, d)   WORD $(0x0E617800 | ((n) << 5) | (d))

// func fft4FirstNEON(xr, xi, yr, yi, w *float32, m int)
TEXT ·fft4FirstNEON(SB), NOSPLIT, $0-48
	MOVD xr+0(FP), R0
	MOVD xi+8(FP), R1
	MOVD yr+16(FP), R2
	MOVD yi+24(FP), R3
	MOVD w+32(FP), R4
	MOVD m+40(FP), R5
	LSL  $2, R5, R6
	MOVD $0, R7

first:
	ADD  R7, R0, R8
	ADD  R7, R1, R9
	VLD1 (R8), [V0.S4]
	VLD1 (R9), [V4.S4]
	ADD  R6, R8
	ADD  R6, R9
	VLD1 (R8), [V1.S4]
	VLD1 (R9), [V5.S4]
	ADD  R6, R8
	ADD  R6, R9
	VLD1 (R8), [V2.S4]
	VLD1 (R9), [V6.S4]
	ADD  R6, R8
	ADD  R6, R9
	VLD1 (R8), [V3.S4]
	VLD1 (R9), [V7.S4]

	FADD4(2, 0, 8)
	FADD4(6, 4, 9)
	FSUB4(2, 0, 10)
	FSUB4(6, 4, 11)
	FADD4(3, 1, 12)
	FADD4(7, 5, 13)
	FSUB4(5, 7, 14)
	FSUB4(3, 1, 15)

	FADD4(12, 8, 16)
	FADD4(13, 9, 20)
	FADD4(14, 10, 0)
	FADD4(15, 11, 1)
	FSUB4(12, 8, 2)
	FSUB4(13, 9, 3)
	FSUB4(14, 10, 4)
	FSUB4(15, 11, 5)

	ADD  R7, R4, R8
	VLD1 (R8), [V24.S4]
	ADD  R6, R8
	VLD1 (R8), [V25.S4]
	ADD  R6, R8
	VLD1 (R8), [V26.S4]
	ADD  R6, R8
	VLD1 (R8), [V27.S4]
	ADD  R6, R8
	VLD1 (R8), [V28.S4]
	ADD  R6, R8
	VLD1 (R8), [V29.S4]

	FMUL4(24, 0, 6)
	FMUL4(25, 1, 7)
	FSUB4(7, 6, 17)
	FMUL4(25, 0, 6)
	FMUL4(24, 1, 7)
	FADD4(7, 6, 21)

	FMUL4(26, 2, 6)
	FMUL4(27, 3, 7)
	FSUB4(7, 6, 18)
	FMUL4(27, 2, 6)
	FMUL4(26, 3, 7)
	FADD4(7, 6, 22)

	FMUL4(28, 4, 6)
	FMUL4(29, 5, 7)
	FSUB4(7, 6, 19)
	FMUL4(29, 4, 6)
	FMUL4(28, 5, 7)
	FADD4(7, 6, 23)

	ADD  R7<<2, R2, R8
	ADD  R7<<2, R3, R9
	VST4 [V16.S4, V17.S4, V18.S4, V19.S4], (R8)
	VST4 [V20.S4, V21.S4, V22.S4, V23.S4], (R9)

	ADD  $16, R7
	CMP  R6, R7
	BLT  first
	RET

// func fft4NEON(xr, xi, yr, yi, w *float32, s, m int)
TEXT ·fft4NEON(SB), NOSPLIT, $0-56
	MOVD xr+0(FP), R0
	MOVD xi+8(FP), R1
	MOVD yr+16(FP), R2
	MOVD yi+24(FP), R3
	MOVD w+32(FP), R4
	MOVD s+40(FP), R5
	MOVD m+48(FP), R6
	LSL  $2, R5, R5
	MUL  R6, R5, R10
	LSL  $2, R6, R6
	MOVD $0, R7

ploop:
	ADD   R7, R4, R8
	VLD1R (R8), [V24.S4]
	ADD   R6, R8
	VLD1R (R8), [V25.S4]
	ADD   R6, R8
	VLD1R (R8), [V26.S4]
	ADD   R6, R8
	VLD1R (R8), [V27.S4]
	ADD   R6, R8
	VLD1R (R8), [V28.S4]
	ADD   R6, R8
	VLD1R (R8), [V29.S4]

	MUL  R7, R5, R11
	ADD  R11, R2, R12
	ADD  R11, R3, R13
	MOVD R0, R14
	MOVD R1, R15
	MOVD $0, R16

qloop:
	ADD  R16, R14, R8
	ADD  R16, R15, R9
	VLD1 (R8), [V0.S4]
	VLD1 (R9), [V4.S4]
	ADD  R10, R8
	ADD  R10, R9
	VLD1 (R8), [V1.S4]
	VLD1 (R9), [V5.S4]
	ADD  R10, R8
	ADD  R10, R9
	VLD1 (R8), [V2.S4]
	VLD1 (R9), [V6.S4]
	ADD  R10, R8
	ADD  R10, R9
	VLD1 (R8), [V3.S4]
	VLD1 (R9), [V7.S4]

	FADD4(2, 0, 8)
	FADD4(6, 4, 9)
	FSUB4(2, 0, 10)
	FSUB4(6, 4, 11)
	FADD4(3, 1, 12)
	FADD4(7, 5, 13)
	FSUB4(5, 7, 14)
	FSUB4(3, 1, 15)

	ADD   R16, R12, R8
	ADD   R16, R13, R9
	FADD4(12, 8, 16)
	FADD4(13, 9, 17)
	VST1  [V16.S4], (R8)
	VST1  [V17.S4], (R9)

	FADD4(14, 10, 0)
	FADD4(15, 11, 1)
	FMUL4(24, 0, 6)
	FMUL4(25, 1, 7)
	FSUB4(7, 6, 16)
	FMUL4(25, 0, 6)
	FMUL4(24, 1, 7)
	FADD4(7, 6, 17)
	ADD   R5, R8
	ADD   R5, R9
	VST1  [V16.S4], (R8)
	VST1  [V17.S4], (R9)

	FSUB4(12, 8, 0)
	FSUB4(13, 9, 1)
	FMUL4(26, 0, 6)
	FMUL4(27, 1, 7)
	FSUB4(7, 6, 16)
	FMUL4(27, 0, 6)
	FMUL4(26, 1, 7)
	FADD4(7, 6, 17)
	ADD   R5, R8
	ADD   R5, R9
	VST1  [V16.S4], (R8)
	VST1  [V17.S4], (R9)

	FSUB4(14, 10, 0)
	FSUB4(15, 11, 1)
	FMUL4(28, 0, 6)
	FMUL4(29, 1, 7)
	FSUB4(7, 6, 16)
	FMUL4(29, 0, 6)
	FMUL4(28, 1, 7)
	FADD4(7, 6, 17)
	ADD   R5, R8
	ADD   R5, R9
	VST1  [V16.S4], (R8)
	VST1  [V17.S4], (R9)

	ADD $16, R16
	CMP R5, R16
	BLT qloop

	ADD R5, R0
	ADD R5, R1
	ADD $4, R7
	CMP R6, R7
	BLT ploop
	RET

// func fft2NEON(xr, xi, yr, yi *float32, s int)
TEXT ·fft2NEON(SB), NOSPLIT, $0-40
	MOVD xr+0(FP), R0
	MOVD xi+8(FP), R1
	MOVD yr+16(FP), R2
	MOVD yi+24(FP), R3
	MOVD s+32(FP), R4
	LSL  $2, R4, R5
	ADD  R5, R0, R6
	ADD  R5, R1, R7
	ADD  R5, R2, R8
	ADD  R5, R3, R9

loop2:
	VLD1.P 16(R0), [V0.S4]
	VLD1.P 16(R6), [V1.S4]
	VLD1.P 16(R1), [V2.S4]
	VLD1.P 16(R7), [V3.S4]
	FADD4(1, 0, 4)
	FSUB4(1, 0, 5)
	FADD4(3, 2, 6)
	FSUB4(3, 2, 7)
	VST1.P [V4.S4], 16(R2)
	VST1.P [V6.S4], 16(R3)
	VST1.P [V5.S4], 16(R8)
	VST1.P [V7.S4], 16(R9)
	SUBS   $4, R4
	BNE    loop2
	RET

// func dct4PreNEON(re, im, in, tr, ti *float32, m int)
TEXT ·dct4PreNEON(SB), NOSPLIT, $0-48
	MOVD re+0(FP), R0
	MOVD im+8(FP), R1
	MOVD in+16(FP), R2
	MOVD tr+24(FP), R3
	MOVD ti+32(FP), R4
	MOVD m+40(FP), R5
	ADD  R5<<2, R2, R6
	SUB  $32, R6
	LSR  $1, R5

pre:
	VLD2   (R2), [V0.S4, V1.S4]
	VLD2   (R6), [V2.S4, V3.S4]
	VREV64 V3.S4, V3.S4
	VEXT   $8, V3.B16, V3.B16, V3.B16
	VLD1.P 16(R3), [V4.S4]
	VLD1.P 16(R4), [V5.S4]

	FMUL4(4, 0, 6)
	FMUL4(5, 3, 7)
	FADD4(7, 6, 6)
	FMUL4(5, 0, 8)
	FMUL4(4, 3, 9)
	FSUB4(9, 8, 8)
	VST1.P [V6.S4], 16(R0)
	VST1.P [V8.S4], 16(R1)

	ADD  $32, R2
	SUB  $32, R6
	SUBS $4, R5
	BNE  pre
	RET

// func dct4PostNEON(u, re, im, tr, ti *float32, m int)
TEXT ·dct4PostNEON(SB), NOSPLIT, $0-48
	MOVD u+0(FP), R0
	MOVD re+8(FP), R1
	MOVD im+16(FP), R2
	MOVD tr+24(FP), R3
	MOVD ti+32(FP), R4
	MOVD m+40(FP), R5
	ADD  R5<<2, R0, R6
	SUB  $32, R6
	LSR  $1, R5
	LSL  $2, R5, R7
	SUB  $16, R7
	LSR  $3, R5
	MOVD $0, R8

post:
	ADD  R8, R1, R9
	ADD  R8, R2, R10
	ADD  R8, R3, R11
	ADD  R8, R4, R12
	VLD1 (R9), [V0.S4]
	VLD1 (R10), [V1.S4]
	VLD1 (R11), [V2.S4]
	VLD1 (R12), [V3.S4]
	FMUL4(2, 0, 4)
	FMUL4(3, 1, 5)
	FSUB4(5, 4, 4)
	FMUL4(3, 0, 5)
	FMUL4(2, 1, 6)
	FADD4(6, 5, 5)

	ADD  R7, R1, R9
	ADD  R7, R2, R10
	ADD  R7, R3, R11
	ADD  R7, R4, R12
	VLD1 (R9), [V0.S4]
	VLD1 (R10), [V1.S4]
	VLD1 (R11), [V2.S4]
	VLD1 (R12), [V3.S4]
	FMUL4(2, 0, 6)
	FMUL4(3, 1, 7)
	FSUB4(7, 6, 6)
	FMUL4(3, 0, 7)
	FMUL4(2, 1, 16)
	FADD4(16, 7, 7)

	VREV64 V7.S4, V7.S4
	VEXT   $8, V7.B16, V7.B16, V17.B16
	VREV64 V5.S4, V5.S4
	VEXT   $8, V5.B16, V5.B16, V19.B16
	VMOV   V4.B16, V16.B16
	VMOV   V6.B16, V18.B16

	VST2 [V16.S4, V17.S4], (R0)
	VST2 [V18.S4, V19.S4], (R6)

	ADD  $32, R0
	SUB  $32, R6
	ADD  $16, R8
	SUB  $16, R7
	SUBS $1, R5
	BNE  post
	RET

// func qmfAnaWindowNEON(u, x, w *float32)
TEXT ·qmfAnaWindowNEON(SB), NOSPLIT, $0-24
	MOVD u+0(FP), R0
	MOVD x+8(FP), R1
	MOVD w+16(FP), R2
	MOVD $16, R3

anaw:
	VLD1  (R1), [V0.S4]
	VLD1  (R2), [V1.S4]
	FMUL4(1, 0, 8)
	ADD   $256, R1, R4
	ADD   $256, R2, R5
	VLD1  (R4), [V0.S4]
	VLD1  (R5), [V1.S4]
	FMUL4(1, 0, 9)
	FADD4(9, 8, 8)
	ADD   $256, R4
	ADD   $256, R5
	VLD1  (R4), [V0.S4]
	VLD1  (R5), [V1.S4]
	FMUL4(1, 0, 9)
	FADD4(9, 8, 8)
	ADD   $256, R4
	ADD   $256, R5
	VLD1  (R4), [V0.S4]
	VLD1  (R5), [V1.S4]
	FMUL4(1, 0, 9)
	FADD4(9, 8, 8)
	ADD   $256, R4
	ADD   $256, R5
	VLD1  (R4), [V0.S4]
	VLD1  (R5), [V1.S4]
	FMUL4(1, 0, 9)
	FADD4(9, 8, 8)
	VST1.P [V8.S4], 16(R0)
	ADD   $16, R1
	ADD   $16, R2
	SUBS  $1, R3
	BNE   anaw
	RET

#define SYNTERM(voff, woff) \
	ADD   $voff, R1, R4 \
	ADD   $woff, R2, R5 \
	VLD1  (R4), [V0.S4] \
	VLD1  (R5), [V1.S4] \
	FMUL4(1, 0, 9) \
	FADD4(9, 8, 8)

// func qmfSynWindowNEON(out, v, w *float32)
TEXT ·qmfSynWindowNEON(SB), NOSPLIT, $0-24
	MOVD  out+0(FP), R0
	MOVD  v+8(FP), R1
	MOVD  w+16(FP), R2
	MOVW  $0x38000000, R6
	VDUP  R6, V15.S4
	MOVD  $16, R3

synw:
	VLD1  (R1), [V0.S4]
	VLD1  (R2), [V1.S4]
	FMUL4(1, 0, 8)
	SYNTERM(768, 256)
	SYNTERM(1024, 512)
	SYNTERM(1792, 768)
	SYNTERM(2048, 1024)
	SYNTERM(2816, 1280)
	SYNTERM(3072, 1536)
	SYNTERM(3840, 1792)
	SYNTERM(4096, 2048)
	SYNTERM(4864, 2304)
	FMUL4(15, 8, 8)
	VST1.P [V8.S4], 16(R0)
	ADD    $16, R1
	ADD    $16, R2
	SUBS   $1, R3
	BNE    synw
	RET

// func sbrHFRowNEON(dst, x0, x1, x2, a0, a1 *complex64, n int)
TEXT ·sbrHFRowNEON(SB), NOSPLIT, $0-56
	MOVD dst+0(FP), R0
	MOVD x0+8(FP), R1
	MOVD x1+16(FP), R2
	MOVD x2+24(FP), R3
	MOVD a0+32(FP), R4
	MOVD a1+40(FP), R5
	MOVD n+48(FP), R6
	LSR  $2, R6

hfrow:
	VLD2.P 32(R1), [V0.S4, V1.S4]
	VLD2.P 32(R2), [V2.S4, V3.S4]
	VLD2.P 32(R3), [V4.S4, V5.S4]
	VLD2.P 32(R4), [V6.S4, V7.S4]
	VLD2.P 32(R5), [V8.S4, V9.S4]
	FMUL4(2, 6, 10)
	FMUL4(3, 7, 11)
	FSUB4(11, 10, 10)
	FMUL4(3, 6, 11)
	FMUL4(2, 7, 12)
	FADD4(12, 11, 11)
	FMUL4(4, 8, 12)
	FMUL4(5, 9, 13)
	FSUB4(13, 12, 12)
	FMUL4(5, 8, 13)
	FMUL4(4, 9, 14)
	FADD4(14, 13, 13)
	FADD4(10, 0, 16)
	FADD4(12, 16, 16)
	FADD4(11, 1, 17)
	FADD4(13, 17, 17)
	VST2.P [V16.S4, V17.S4], 32(R0)
	SUBS   $1, R6
	BNE    hfrow
	RET

// func sbrGainRowNEON(dst, x *complex64, gain, nq *float32, noise *complex64, n int)
TEXT ·sbrGainRowNEON(SB), NOSPLIT, $0-48
	MOVD dst+0(FP), R0
	MOVD x+8(FP), R1
	MOVD gain+16(FP), R2
	MOVD nq+24(FP), R3
	MOVD noise+32(FP), R4
	MOVD n+40(FP), R6
	LSR  $2, R6

gainrow:
	VLD2.P 32(R1), [V0.S4, V1.S4]
	VLD2.P 32(R4), [V2.S4, V3.S4]
	VLD1.P 16(R2), [V4.S4]
	VLD1.P 16(R3), [V5.S4]
	FMUL4(4, 0, 16)
	FMUL4(5, 2, 18)
	FADD4(18, 16, 16)
	FMUL4(4, 1, 17)
	FMUL4(5, 3, 19)
	FADD4(19, 17, 17)
	VST2.P [V16.S4, V17.S4], 32(R0)
	SUBS   $1, R6
	BNE    gainrow
	RET

#define PSSTAGENEON(w, q, a) \
	VLD2   (w), [V4.S4, V5.S4] \
	VLD2.P 32(q), [V6.S4, V7.S4] \
	VLD1.P 16(a), [V8.S4] \
	FMUL4(4, 6, 10) \
	FMUL4(5, 7, 11) \
	FSUB4(11, 10, 10) \
	FMUL4(5, 6, 11) \
	FMUL4(4, 7, 12) \
	FADD4(12, 11, 11) \
	FMUL4(8, 10, 12) \
	FADD4(12, 2, 16) \
	FMUL4(8, 11, 13) \
	FADD4(13, 3, 17) \
	VST2.P [V16.S4, V17.S4], 32(w) \
	FMUL4(8, 16, 12) \
	FSUB4(12, 10, 2) \
	FMUL4(8, 17, 13) \
	FSUB4(13, 11, 3)

// func psAllpassRowNEON(d, x, in2, w0, w1, w2, c *complex64, a, r *float32, n int)
TEXT ·psAllpassRowNEON(SB), NOSPLIT, $0-80
	MOVD d+0(FP), R0
	MOVD x+8(FP), R1
	MOVD in2+16(FP), R2
	MOVD w0+24(FP), R3
	MOVD w1+32(FP), R4
	MOVD w2+40(FP), R5
	MOVD c+48(FP), R6
	MOVD a+56(FP), R10
	MOVD r+64(FP), R13
	MOVD n+72(FP), R14
	ADD  $400, R6, R7
	ADD  $800, R6, R8
	ADD  $1200, R6, R9
	ADD  $200, R10, R11
	ADD  $400, R10, R12
	LSR  $2, R14

aprow:
	VLD2   (R2), [V0.S4, V1.S4]
	VLD2.P 32(R6), [V6.S4, V7.S4]
	FMUL4(0, 6, 2)
	FMUL4(1, 7, 10)
	FSUB4(10, 2, 2)
	FMUL4(1, 6, 3)
	FMUL4(0, 7, 10)
	FADD4(10, 3, 3)
	VLD2.P 32(R1), [V4.S4, V5.S4]
	VST2.P [V4.S4, V5.S4], 32(R2)
	PSSTAGENEON(R3, R7, R10)
	PSSTAGENEON(R4, R8, R11)
	PSSTAGENEON(R5, R9, R12)
	VLD1.P 16(R13), [V8.S4]
	FMUL4(8, 2, 16)
	FMUL4(8, 3, 17)
	VST2.P [V16.S4, V17.S4], 32(R0)
	SUBS   $1, R14
	BNE    aprow
	RET

#define HYBTAPNEON(boff) \
	ADD     $boff, R1, R5 \
	VLD2    (R5), [V2.S4, V3.S4] \
	VLD1R.P 4(R6), [V6.S4] \
	VLD1R.P 4(R6), [V7.S4] \
	FMUL4(2, 6, 8) \
	FMUL4(3, 7, 9) \
	FSUB4(9, 8, 8) \
	FADD4(8, 0, 0) \
	FMUL4(3, 6, 8) \
	FMUL4(2, 7, 9) \
	FADD4(9, 8, 8) \
	FADD4(8, 1, 1)

// func psHybridFIRNEON(out, buf, flt *complex64, n int)
TEXT ·psHybridFIRNEON(SB), NOSPLIT, $0-32
	MOVD out+0(FP), R0
	MOVD buf+8(FP), R1
	MOVD flt+16(FP), R2
	MOVD n+24(FP), R3
	LSR  $2, R3

hybfir:
	VEOR V0.B16, V0.B16, V0.B16
	VEOR V1.B16, V1.B16, V1.B16
	MOVD R2, R6
	HYBTAPNEON(96)
	HYBTAPNEON(88)
	HYBTAPNEON(80)
	HYBTAPNEON(72)
	HYBTAPNEON(64)
	HYBTAPNEON(56)
	HYBTAPNEON(48)
	HYBTAPNEON(40)
	HYBTAPNEON(32)
	HYBTAPNEON(24)
	HYBTAPNEON(16)
	HYBTAPNEON(8)
	HYBTAPNEON(0)
	VST2.P [V0.S4, V1.S4], 32(R0)
	ADD    $32, R1
	SUBS   $1, R3
	BNE    hybfir
	RET

#define MIXCOEFNEON(fp, dp, re, im) \
	VLD2.P 32(dp), [V8.S4, V9.S4] \
	VLD2.P 32(fp), [V10.S4, V11.S4] \
	FMUL4(12, 8, 8) \
	FMUL4(12, 9, 9) \
	FADD4(8, 10, re) \
	FADD4(9, 11, im)

#define MIXOUTNEON(ar, ai, br, bi, dst) \
	FMUL4(16, ar, 8) \
	FMUL4(17, ai, 9) \
	FSUB4(9, 8, 8) \
	FMUL4(18, br, 10) \
	FMUL4(19, bi, 11) \
	FSUB4(11, 10, 10) \
	FADD4(10, 8, 20) \
	FMUL4(17, ar, 8) \
	FMUL4(16, ai, 9) \
	FADD4(9, 8, 8) \
	FMUL4(19, br, 10) \
	FMUL4(18, bi, 11) \
	FADD4(11, 10, 10) \
	FADD4(10, 8, 21) \
	VST2.P [V20.S4, V21.S4], 32(dst)

// func psMixRowNEON(l, r, s, d, hf, hd *complex64, t float32, n int)
TEXT ·psMixRowNEON(SB), NOSPLIT, $0-64
	MOVD  l+0(FP), R0
	MOVD  r+8(FP), R1
	MOVD  s+16(FP), R2
	MOVD  d+24(FP), R3
	MOVD  hf+32(FP), R4
	MOVD  hd+40(FP), R8
	MOVWU t+48(FP), R13
	VDUP  R13, V12.S4
	MOVD  n+56(FP), R12
	ADD   $728, R4, R5
	ADD   $1456, R4, R6
	ADD   $2184, R4, R7
	ADD   $728, R8, R9
	ADD   $1456, R8, R10
	ADD   $2184, R8, R11
	LSR   $2, R12

mixrow:
	MIXCOEFNEON(R4, R8, 0, 1)
	MIXCOEFNEON(R5, R9, 2, 3)
	MIXCOEFNEON(R6, R10, 4, 5)
	MIXCOEFNEON(R7, R11, 6, 7)
	VLD2.P 32(R2), [V16.S4, V17.S4]
	VLD2.P 32(R3), [V18.S4, V19.S4]
	MIXOUTNEON(0, 1, 4, 5, R0)
	MIXOUTNEON(2, 3, 6, 7, R1)
	SUBS   $1, R12
	BNE    mixrow
	RET

// func qmfAnaPreNEON(re, im, u, tw *float32)
TEXT ·qmfAnaPreNEON(SB), NOSPLIT, $0-32
	MOVD re+0(FP), R0
	MOVD im+8(FP), R1
	MOVD u+16(FP), R2
	MOVD tw+24(FP), R3
	ADD  $128, R3, R4
	MOVD $8, R5

anapre:
	VLD2.P 32(R2), [V0.S4, V1.S4]
	VLD1.P 16(R3), [V2.S4]
	VLD1.P 16(R4), [V3.S4]
	FMUL4(0, 2, 4)
	FMUL4(1, 3, 5)
	FSUB4(5, 4, 4)
	VST1.P [V4.S4], 16(R0)
	FMUL4(1, 2, 6)
	FMUL4(0, 3, 7)
	FADD4(7, 6, 6)
	VST1.P [V6.S4], 16(R1)
	SUBS   $1, R5
	BNE    anapre
	RET

// func qmfAnaPostNEON(out *complex64, or, oi, tw *float32)
TEXT ·qmfAnaPostNEON(SB), NOSPLIT, $0-32
	MOVD out+0(FP), R0
	MOVD or+8(FP), R1
	MOVD oi+16(FP), R2
	MOVD tw+24(FP), R4
	ADD  $112, R1, R8
	ADD  $112, R2, R9
	ADD  $256, R4, R4
	ADD  $128, R4, R5
	ADD  $256, R4, R6
	ADD  $384, R4, R7
	MOVD $8, R10

anapost:
	VLD1.P 16(R1), [V0.S4]
	VLD1.P 16(R2), [V1.S4]
	VLD1   (R8), [V2.S4]
	VREV64 V2.S4, V2.S4
	VEXT   $8, V2.B16, V2.B16, V2.B16
	VLD1   (R9), [V3.S4]
	VREV64 V3.S4, V3.S4
	VEXT   $8, V3.B16, V3.B16, V3.B16
	SUB    $16, R8
	SUB    $16, R9
	FADD4(2, 0, 4)
	FSUB4(3, 1, 5)
	FSUB4(2, 0, 6)
	FADD4(3, 1, 7)
	VLD1.P 16(R4), [V8.S4]
	VLD1.P 16(R5), [V9.S4]
	VLD1.P 16(R6), [V10.S4]
	VLD1.P 16(R7), [V11.S4]
	FMUL4(4, 8, 12)
	FMUL4(5, 9, 13)
	FSUB4(13, 12, 12)
	FMUL4(6, 10, 13)
	FMUL4(7, 11, 14)
	FSUB4(14, 13, 13)
	FADD4(13, 12, 20)
	FMUL4(5, 8, 12)
	FMUL4(4, 9, 13)
	FADD4(13, 12, 12)
	FMUL4(7, 10, 13)
	FMUL4(6, 11, 14)
	FADD4(14, 13, 13)
	FADD4(13, 12, 21)
	VST2.P [V20.S4, V21.S4], 32(R0)
	SUBS   $1, R10
	BNE    anapost
	RET

// func qmfSynPreNEON(re, im *float32, x *complex64)
TEXT ·qmfSynPreNEON(SB), NOSPLIT, $0-24
	MOVD re+0(FP), R0
	MOVD im+8(FP), R1
	MOVD x+16(FP), R2
	ADD  $480, R2, R3
	MOVD $16, R4

synpre:
	VLD2.P 32(R2), [V0.S4, V1.S4]
	VST1.P [V0.S4], 16(R0)
	VLD2   (R3), [V2.S4, V3.S4]
	VREV64 V3.S4, V3.S4
	VEXT   $8, V3.B16, V3.B16, V3.B16
	VST1.P [V3.S4], 16(R1)
	SUB    $32, R3
	SUBS   $1, R4
	BNE    synpre
	RET

// func qmfSynPostNEON(v, c, s *float32)
TEXT ·qmfSynPostNEON(SB), NOSPLIT, $0-24
	MOVD v+0(FP), R0
	MOVD c+8(FP), R1
	MOVD s+16(FP), R2
	ADD  $480, R0, R3
	MOVW $0x80000000, R6
	VDUP R6, V31.S4
	MOVD $8, R4

synpost:
	VLD2.P 32(R1), [V0.S4, V1.S4]
	VLD2.P 32(R2), [V2.S4, V3.S4]
	VEOR   V31.B16, V3.B16, V3.B16
	FSUB4(0, 2, 4)
	FSUB4(1, 3, 5)
	VST2.P [V4.S4, V5.S4], 32(R0)
	FADD4(2, 0, 6)
	FADD4(3, 1, 7)
	VREV64 V7.S4, V20.S4
	VEXT   $8, V20.B16, V20.B16, V20.B16
	VREV64 V6.S4, V21.S4
	VEXT   $8, V21.B16, V21.B16, V21.B16
	VST2   [V20.S4, V21.S4], (R3)
	SUB    $32, R3
	SUBS   $1, R4
	BNE    synpost
	RET

#define COVLOADNEON(addr, re, im) \
	VLD2   (addr), [V20.S2, V21.S2] \
	FCVTL2(20, re) \
	FCVTL2(21, im)

#define COVTERMNEON(a, b, c, d, op, acc) \
	FMUL2(b, a, 14) \
	FMUL2(d, c, 15) \
	op(15, 14, 14) \
	FADD2(14, acc, acc)

// func sbrCovNEON(cov *float64, x *complex64, n, lf int)
TEXT ·sbrCovNEON(SB), NOSPLIT, $0-32
	MOVD cov+0(FP), R0
	MOVD x+8(FP), R1
	MOVD n+16(FP), R2
	MOVD lf+24(FP), R3
	ADD  $6, R3
	LSR  $1, R2

covgroup:
	COVLOADNEON(R1, 10, 11)
	ADD  $256, R1, R4
	COVLOADNEON(R4, 8, 9)
	ADD  $256, R4
	VEOR V0.B16, V0.B16, V0.B16
	VEOR V1.B16, V1.B16, V1.B16
	VEOR V2.B16, V2.B16, V2.B16
	VEOR V3.B16, V3.B16, V3.B16
	VEOR V4.B16, V4.B16, V4.B16
	VEOR V5.B16, V5.B16, V5.B16
	VEOR V6.B16, V6.B16, V6.B16
	VEOR V7.B16, V7.B16, V7.B16
	MOVD R3, R5

covrow:
	COVLOADNEON(R4, 12, 13)
	COVTERMNEON(12, 8, 13, 9, FADD2, 0)
	COVTERMNEON(13, 8, 12, 9, FSUB2, 1)
	COVTERMNEON(12, 10, 13, 11, FADD2, 2)
	COVTERMNEON(13, 10, 12, 11, FSUB2, 3)
	COVTERMNEON(8, 8, 9, 9, FADD2, 4)
	COVTERMNEON(8, 10, 9, 11, FADD2, 5)
	COVTERMNEON(9, 10, 8, 11, FSUB2, 6)
	COVTERMNEON(10, 10, 11, 11, FADD2, 7)
	VMOV V8.B16, V10.B16
	VMOV V9.B16, V11.B16
	VMOV V12.B16, V8.B16
	VMOV V13.B16, V9.B16
	ADD  $256, R4
	SUBS $1, R5
	BNE  covrow

	MOVD R0, R6
	VST1 [V0.D2], (R6)
	ADD  $256, R6
	VST1 [V1.D2], (R6)
	ADD  $256, R6
	VST1 [V2.D2], (R6)
	ADD  $256, R6
	VST1 [V3.D2], (R6)
	ADD  $256, R6
	VST1 [V4.D2], (R6)
	ADD  $256, R6
	VST1 [V5.D2], (R6)
	ADD  $256, R6
	VST1 [V6.D2], (R6)
	ADD  $256, R6
	VST1 [V7.D2], (R6)
	ADD  $16, R0
	ADD  $16, R1
	SUBS $1, R2
	BNE  covgroup
	RET

// func sbrSmoothRowNEON(dst, r0, r1, r2, r3, r4, h *float32, n int)
TEXT ·sbrSmoothRowNEON(SB), NOSPLIT, $0-64
	MOVD  dst+0(FP), R0
	MOVD  r0+8(FP), R1
	MOVD  r1+16(FP), R2
	MOVD  r2+24(FP), R3
	MOVD  r3+32(FP), R4
	MOVD  r4+40(FP), R5
	MOVD  h+48(FP), R6
	MOVD  n+56(FP), R7
	VLD1R.P 4(R6), [V8.S4]
	VLD1R.P 4(R6), [V9.S4]
	VLD1R.P 4(R6), [V10.S4]
	VLD1R.P 4(R6), [V11.S4]
	VLD1R   (R6), [V12.S4]
	LSR   $2, R7

smooth:
	VLD1.P 16(R1), [V0.S4]
	VLD1.P 16(R2), [V1.S4]
	VLD1.P 16(R3), [V2.S4]
	VLD1.P 16(R4), [V3.S4]
	VLD1.P 16(R5), [V4.S4]
	FMUL4(8, 0, 0)
	FMUL4(9, 1, 1)
	FADD4(1, 0, 0)
	FMUL4(10, 2, 2)
	FADD4(2, 0, 0)
	FMUL4(11, 3, 3)
	FADD4(3, 0, 0)
	FMUL4(12, 4, 4)
	FADD4(4, 0, 0)
	VST1.P [V0.S4], 16(R0)
	SUBS   $1, R7
	BNE    smooth
	RET

// func winAddNEON(d, a, s, w *float32, n int)
TEXT ·winAddNEON(SB), NOSPLIT, $0-40
	MOVD d+0(FP), R0
	MOVD a+8(FP), R1
	MOVD s+16(FP), R2
	MOVD w+24(FP), R3
	MOVD n+32(FP), R4
	LSR  $2, R4

winAdd:
	VLD1.P 16(R2), [V0.S4]
	VLD1.P 16(R3), [V1.S4]
	VLD1.P 16(R1), [V2.S4]
	FMUL4(1, 0, 0)
	FADD4(0, 2, 2)
	VST1.P [V2.S4], 16(R0)
	SUBS   $1, R4
	BNE    winAdd
	RET

// func winSubNEON(d, a, s, w *float32, n int)
TEXT ·winSubNEON(SB), NOSPLIT, $0-40
	MOVD d+0(FP), R0
	MOVD a+8(FP), R1
	MOVD s+16(FP), R2
	MOVD w+24(FP), R3
	MOVD n+32(FP), R4
	LSR  $2, R4

winSub:
	VLD1.P 16(R2), [V0.S4]
	VLD1.P 16(R3), [V1.S4]
	VLD1.P 16(R1), [V2.S4]
	FMUL4(1, 0, 0)
	FSUB4(0, 2, 2)
	VST1.P [V2.S4], 16(R0)
	SUBS   $1, R4
	BNE    winSub
	RET

// func winSubRevNEON(d, a, s, w *float32, n int)
TEXT ·winSubRevNEON(SB), NOSPLIT, $0-40
	MOVD d+0(FP), R0
	MOVD a+8(FP), R1
	MOVD s+16(FP), R2
	MOVD w+24(FP), R3
	MOVD n+32(FP), R4
	ADD  R4<<2, R2, R2
	SUB  $16, R2
	LSR  $2, R4

winSubRev:
	VLD1   (R2), [V0.S4]
	VREV64 V0.S4, V0.S4
	VEXT   $8, V0.B16, V0.B16, V0.B16
	VLD1.P 16(R3), [V1.S4]
	VLD1.P 16(R1), [V2.S4]
	FMUL4(1, 0, 0)
	FSUB4(0, 2, 2)
	VST1.P [V2.S4], 16(R0)
	SUB    $16, R2
	SUBS   $1, R4
	BNE    winSubRev
	RET

// func interleave2NEON(dst, a, b *float32, n int)
TEXT ·interleave2NEON(SB), NOSPLIT, $0-32
	MOVD dst+0(FP), R0
	MOVD a+8(FP), R1
	MOVD b+16(FP), R2
	MOVD n+24(FP), R3
	LSR  $2, R3

ilv2:
	VLD1.P 16(R1), [V0.S4]
	VLD1.P 16(R2), [V1.S4]
	VST2.P [V0.S4, V1.S4], 32(R0)
	SUBS   $1, R3
	BNE    ilv2
	RET

#define FFT32BFLYN \
	FADD4(2, 0, 8) \
	FADD4(6, 4, 9) \
	FSUB4(2, 0, 10) \
	FSUB4(6, 4, 11) \
	FADD4(3, 1, 12) \
	FADD4(7, 5, 13) \
	FSUB4(5, 7, 14) \
	FSUB4(3, 1, 15) \
	FADD4(12, 8, 0) \
	FADD4(13, 9, 4) \
	FADD4(14, 10, 1) \
	FADD4(15, 11, 5) \
	FSUB4(12, 8, 2) \
	FSUB4(13, 9, 6) \
	FSUB4(14, 10, 3) \
	FSUB4(15, 11, 7)

#define FFT32CMULN(vr, vi, wr, wi) \
	ADD   $wr, R4, R5 \
	VLD1  (R5), [V28.S4] \
	ADD   $wi, R4, R5 \
	VLD1  (R5), [V29.S4] \
	FMUL4(28, vr, 24) \
	FMUL4(29, vi, 25) \
	FMUL4(29, vr, 26) \
	FMUL4(28, vi, 27) \
	FSUB4(25, 24, vr) \
	FADD4(27, 26, vi)

#define FFT32LDN(base, a, b, c, d, r0, r1, r2, r3) \
	ADD  $a, base, R5 \
	VLD1 (R5), [r0] \
	ADD  $b, base, R5 \
	VLD1 (R5), [r1] \
	ADD  $c, base, R5 \
	VLD1 (R5), [r2] \
	ADD  $d, base, R5 \
	VLD1 (R5), [r3]

#define FFT32STAGE1N(h) \
	FFT32LDN(R0, (16*h), (32+16*h), (64+16*h), (96+16*h), V0.S4, V1.S4, V2.S4, V3.S4) \
	FFT32LDN(R1, (16*h), (32+16*h), (64+16*h), (96+16*h), V4.S4, V5.S4, V6.S4, V7.S4) \
	FFT32BFLYN \
	FFT32CMULN(1, 5, (16*h), (32+16*h)) \
	FFT32CMULN(2, 6, (64+16*h), (96+16*h)) \
	FFT32CMULN(3, 7, (128+16*h), (160+16*h)) \
	ADD  $(64*h), R2, R5 \
	VST4 [V0.S4, V1.S4, V2.S4, V3.S4], (R5) \
	ADD  $(64*h), R3, R5 \
	VST4 [V4.S4, V5.S4, V6.S4, V7.S4], (R5)

#define FFT32STAGE2N(p) \
	FFT32LDN(R2, (16*p), (32+16*p), (64+16*p), (96+16*p), V0.S4, V1.S4, V2.S4, V3.S4) \
	FFT32LDN(R3, (16*p), (32+16*p), (64+16*p), (96+16*p), V4.S4, V5.S4, V6.S4, V7.S4) \
	FFT32BFLYN \
	FFT32CMULN(1, 5, (192+16*p), (224+16*p)) \
	FFT32CMULN(2, 6, (256+16*p), (288+16*p)) \
	FFT32CMULN(3, 7, (320+16*p), (352+16*p))

#define FFT32OUTN(a, b, base, k) \
	FADD4(b, a, 24) \
	FSUB4(b, a, 25) \
	ADD   $(16*k), base, R5 \
	VST1  [V24.S4], (R5) \
	ADD   $(64+16*k), base, R5 \
	VST1  [V25.S4], (R5)

// func fft32NEON(xr, xi, yr, yi, tw *float32)
TEXT ·fft32NEON(SB), NOSPLIT, $0-40
	MOVD xr+0(FP), R0
	MOVD xi+8(FP), R1
	MOVD yr+16(FP), R2
	MOVD yi+24(FP), R3
	MOVD tw+32(FP), R4

	FFT32STAGE1N(0)
	FFT32STAGE1N(1)

	FFT32STAGE2N(0)
	VMOV V0.B16, V16.B16
	VMOV V1.B16, V17.B16
	VMOV V2.B16, V18.B16
	VMOV V3.B16, V19.B16
	VMOV V4.B16, V20.B16
	VMOV V5.B16, V21.B16
	VMOV V6.B16, V22.B16
	VMOV V7.B16, V23.B16
	FFT32STAGE2N(1)

	FFT32OUTN(16, 0, R2, 0)
	FFT32OUTN(17, 1, R2, 1)
	FFT32OUTN(18, 2, R2, 2)
	FFT32OUTN(19, 3, R2, 3)
	FFT32OUTN(20, 4, R3, 0)
	FFT32OUTN(21, 5, R3, 1)
	FFT32OUTN(22, 6, R3, 2)
	FFT32OUTN(23, 7, R3, 3)
	RET
