//go:build amd64 && !noasm

#include "textflag.h"

TEXT ·cpuidAVX2(SB), NOSPLIT, $0-1
	MOVL $0, AX
	CPUID
	CMPL AX, $7
	JL   no

	MOVL $1, AX
	MOVL $0, CX
	CPUID
	BTL  $27, CX
	JNC  no

	MOVL   $0, CX
	XGETBV
	ANDL   $6, AX
	CMPL   AX, $6
	JNE    no

	MOVL $7, AX
	MOVL $0, CX
	CPUID
	BTL  $5, BX
	JNC  no

	MOVB $1, ret+0(FP)
	RET

no:
	MOVB $0, ret+0(FP)
	RET

// BFLY4 computes the radix-4 butterfly of a=X0/X4, b=X1/X5, c=X2/X6,
// d=X3/X7 (re/im) into y0..y3 before twiddles: X8/X9 = t0+t2,
// X10/X11 = t1+t3, X12/X13 = t0-t2, X14/X15 = t1-t3.
#define BFLY4SSE \
	MOVAPS X0, X8  \
	ADDPS  X2, X8  \
	MOVAPS X4, X9  \
	ADDPS  X6, X9  \
	SUBPS  X2, X0  \
	SUBPS  X6, X4  \
	MOVAPS X1, X10 \
	ADDPS  X3, X10 \
	MOVAPS X5, X11 \
	ADDPS  X7, X11 \
	SUBPS  X5, X7  \
	SUBPS  X3, X1  \
	MOVAPS X8, X12 \
	SUBPS  X10, X12 \
	MOVAPS X9, X13 \
	SUBPS  X11, X13 \
	ADDPS  X10, X8 \
	ADDPS  X11, X9 \
	MOVAPS X0, X10 \
	ADDPS  X7, X10 \
	MOVAPS X4, X11 \
	ADDPS  X1, X11 \
	MOVAPS X0, X14 \
	SUBPS  X7, X14 \
	MOVAPS X4, X15 \
	SUBPS  X1, X15

// CMULSSE multiplies (re, im) by (wr, wi) in place, using X0..X3 as scratch:
// re' = re*wr - im*wi, im' = re*wi + im*wr.
#define CMULSSE(re, im, wr, wi) \
	MOVAPS re, X0 \
	MULPS  wr, X0 \
	MOVAPS im, X1 \
	MULPS  wi, X1 \
	SUBPS  X1, X0 \
	MULPS  wi, re \
	MULPS  wr, im \
	ADDPS  re, im \
	MOVAPS X0, re

// func fft4FirstSSE(xr, xi, yr, yi, w *float32, m int)
TEXT ·fft4FirstSSE(SB), NOSPLIT, $0-48
	MOVQ xr+0(FP), SI
	MOVQ xi+8(FP), DI
	MOVQ yr+16(FP), R8
	MOVQ yi+24(FP), R9
	MOVQ w+32(FP), DX
	MOVQ m+40(FP), R10
	SHLQ $2, R10
	LEAQ (R10)(R10*2), R11
	XORQ AX, AX

first:
	MOVUPS (SI)(AX*1), X0
	MOVUPS (DI)(AX*1), X4
	LEAQ   (SI)(R10*1), BX
	LEAQ   (DI)(R10*1), CX
	MOVUPS (BX)(AX*1), X1
	MOVUPS (CX)(AX*1), X5
	LEAQ   (SI)(R10*2), BX
	LEAQ   (DI)(R10*2), CX
	MOVUPS (BX)(AX*1), X2
	MOVUPS (CX)(AX*1), X6
	LEAQ   (SI)(R11*1), BX
	LEAQ   (DI)(R11*1), CX
	MOVUPS (BX)(AX*1), X3
	MOVUPS (CX)(AX*1), X7

	BFLY4SSE

	LEAQ   (DX)(AX*1), BX
	MOVUPS (BX), X2
	MOVUPS (BX)(R10*1), X3
	MOVAPS X10, X4
	MOVAPS X11, X5
	CMULSSE(X4, X5, X2, X3)
	MOVAPS X4, X10
	MOVAPS X5, X11
	MOVUPS (BX)(R10*2), X2
	MOVUPS (BX)(R11*1), X3
	MOVAPS X12, X4
	MOVAPS X13, X5
	CMULSSE(X4, X5, X2, X3)
	MOVAPS X4, X12
	MOVAPS X5, X13
	LEAQ   (BX)(R10*4), BX
	MOVUPS (BX), X2
	MOVUPS (BX)(R10*1), X3
	MOVAPS X14, X4
	MOVAPS X15, X5
	CMULSSE(X4, X5, X2, X3)
	MOVAPS X4, X14
	MOVAPS X5, X15

	// re rows X8, X10, X12, X14 -> columns
	MOVAPS   X8, X0
	UNPCKLPS X10, X0
	MOVAPS   X8, X1
	UNPCKHPS X10, X1
	MOVAPS   X12, X2
	UNPCKLPS X14, X2
	MOVAPS   X12, X3
	UNPCKHPS X14, X3
	MOVAPS   X0, X4
	MOVLHPS  X2, X4
	MOVHLPS  X0, X2
	MOVAPS   X1, X5
	MOVLHPS  X3, X5
	MOVHLPS  X1, X3
	LEAQ     (R8)(AX*4), BX
	MOVUPS   X4, (BX)
	MOVUPS   X2, 16(BX)
	MOVUPS   X5, 32(BX)
	MOVUPS   X3, 48(BX)

	// im rows X9, X11, X13, X15
	MOVAPS   X9, X0
	UNPCKLPS X11, X0
	MOVAPS   X9, X1
	UNPCKHPS X11, X1
	MOVAPS   X13, X2
	UNPCKLPS X15, X2
	MOVAPS   X13, X3
	UNPCKHPS X15, X3
	MOVAPS   X0, X4
	MOVLHPS  X2, X4
	MOVHLPS  X0, X2
	MOVAPS   X1, X5
	MOVLHPS  X3, X5
	MOVHLPS  X1, X3
	LEAQ     (R9)(AX*4), BX
	MOVUPS   X4, (BX)
	MOVUPS   X2, 16(BX)
	MOVUPS   X5, 32(BX)
	MOVUPS   X3, 48(BX)

	ADDQ $16, AX
	CMPQ AX, R10
	JLT  first
	RET

// func fft4SSE(xr, xi, yr, yi, w *float32, s, m int)
TEXT ·fft4SSE(SB), NOSPLIT, $0-56
	MOVQ xr+0(FP), SI
	MOVQ xi+8(FP), DI
	MOVQ yr+16(FP), R8
	MOVQ yi+24(FP), R9
	MOVQ w+32(FP), DX
	MOVQ s+40(FP), R12
	MOVQ m+48(FP), R10
	SHLQ $2, R12          // S = 4s bytes
	MOVQ R12, R13
	IMULQ R10, R13        // SM = 4sm bytes
	SHLQ $2, R10          // M4 = 4m bytes
	LEAQ (R13)(R13*2), R14 // 3SM
	XORQ R15, R15         // p bytes (4p)

ploops:
	LEAQ   (DX)(R15*1), BX
	MOVSS  (BX), X8
	SHUFPS $0, X8, X8
	MOVSS  (BX)(R10*1), X9
	SHUFPS $0, X9, X9
	MOVSS  (BX)(R10*2), X10
	SHUFPS $0, X10, X10
	LEAQ   (R10)(R10*2), CX
	MOVSS  (BX)(CX*1), X11
	SHUFPS $0, X11, X11
	LEAQ   (BX)(R10*4), BX
	MOVSS  (BX), X12
	SHUFPS $0, X12, X12
	MOVSS  (BX)(R10*1), X13
	SHUFPS $0, X13, X13
	MOVQ   R15, AX
	IMULQ  R12, AX
	XORQ   R11, R11

qloops:
	MOVQ   SI, BX
	ADDQ   R11, BX
	MOVUPS (BX), X0
	MOVUPS (BX)(R13*1), X1
	MOVUPS (BX)(R13*2), X2
	MOVUPS (BX)(R14*1), X3
	MOVQ   DI, CX
	ADDQ   R11, CX
	MOVUPS (CX), X4
	MOVUPS (CX)(R13*1), X5
	MOVUPS (CX)(R13*2), X6
	MOVUPS (CX)(R14*1), X7

	MOVAPS X0, X14
	ADDPS  X2, X14 // t0r
	SUBPS  X2, X0  // t1r
	MOVAPS X4, X15
	ADDPS  X6, X15 // t0i
	SUBPS  X6, X4  // t1i
	MOVAPS X1, X2
	ADDPS  X3, X2  // t2r
	MOVAPS X5, X6
	ADDPS  X7, X6  // t2i
	SUBPS  X5, X7  // t3r = i3 - i1
	SUBPS  X3, X1  // t3i = r1 - r3

	MOVQ   R8, BX
	ADDQ   AX, BX
	ADDQ   R11, BX
	MOVQ   R9, CX
	ADDQ   AX, CX
	ADDQ   R11, CX

	MOVAPS X14, X3
	ADDPS  X2, X3
	MOVUPS X3, (BX)
	MOVAPS X15, X3
	ADDPS  X6, X3
	MOVUPS X3, (CX)

	SUBPS  X2, X14 // t0r - t2r
	SUBPS  X6, X15 // t0i - t2i

	MOVAPS X0, X2
	ADDPS  X7, X2  // y1r
	MOVAPS X4, X6
	ADDPS  X1, X6  // y1i
	SUBPS  X7, X0  // y3r
	SUBPS  X1, X4  // y3i

	MOVAPS X2, X3
	MULPS  X8, X3
	MOVAPS X6, X5
	MULPS  X9, X5
	SUBPS  X5, X3
	MULPS  X9, X2
	MULPS  X8, X6
	ADDPS  X6, X2
	ADDQ   R12, BX
	ADDQ   R12, CX
	MOVUPS X3, (BX)
	MOVUPS X2, (CX)

	MOVAPS X14, X3
	MULPS  X10, X3
	MOVAPS X15, X5
	MULPS  X11, X5
	SUBPS  X5, X3
	MULPS  X11, X14
	MULPS  X10, X15
	ADDPS  X15, X14
	ADDQ   R12, BX
	ADDQ   R12, CX
	MOVUPS X3, (BX)
	MOVUPS X14, (CX)

	MOVAPS X0, X3
	MULPS  X12, X3
	MOVAPS X4, X5
	MULPS  X13, X5
	SUBPS  X5, X3
	MULPS  X13, X0
	MULPS  X12, X4
	ADDPS  X4, X0
	ADDQ   R12, BX
	ADDQ   R12, CX
	MOVUPS X3, (BX)
	MOVUPS X0, (CX)

	ADDQ $16, R11
	CMPQ R11, R12
	JLT  qloops

	ADDQ R12, SI
	ADDQ R12, DI
	ADDQ $4, R15
	CMPQ R15, R10
	JLT  ploops
	RET

// func fft4AVX2(xr, xi, yr, yi, w *float32, s, m int)
TEXT ·fft4AVX2(SB), NOSPLIT, $0-56
	MOVQ xr+0(FP), SI
	MOVQ xi+8(FP), DI
	MOVQ yr+16(FP), R8
	MOVQ yi+24(FP), R9
	MOVQ w+32(FP), DX
	MOVQ s+40(FP), R12
	MOVQ m+48(FP), R10
	SHLQ $2, R12
	MOVQ R12, R13
	IMULQ R10, R13
	SHLQ $2, R10
	LEAQ (R13)(R13*2), R14
	XORQ R15, R15

ploopa:
	LEAQ         (DX)(R15*1), BX
	VBROADCASTSS (BX), Y8
	VBROADCASTSS (BX)(R10*1), Y9
	VBROADCASTSS (BX)(R10*2), Y10
	LEAQ         (R10)(R10*2), CX
	VBROADCASTSS (BX)(CX*1), Y11
	LEAQ         (BX)(R10*4), BX
	VBROADCASTSS (BX), Y12
	VBROADCASTSS (BX)(R10*1), Y13
	MOVQ         R15, AX
	IMULQ        R12, AX
	XORQ         R11, R11

qloopa:
	MOVQ    SI, BX
	ADDQ    R11, BX
	VMOVUPS (BX), Y0
	VMOVUPS (BX)(R13*1), Y1
	VMOVUPS (BX)(R13*2), Y2
	VMOVUPS (BX)(R14*1), Y3
	MOVQ    DI, CX
	ADDQ    R11, CX
	VMOVUPS (CX), Y4
	VMOVUPS (CX)(R13*1), Y5
	VMOVUPS (CX)(R13*2), Y6
	VMOVUPS (CX)(R14*1), Y7

	VADDPS Y2, Y0, Y14 // t0r
	VSUBPS Y2, Y0, Y0  // t1r
	VADDPS Y6, Y4, Y15 // t0i
	VSUBPS Y6, Y4, Y4  // t1i
	VADDPS Y3, Y1, Y2  // t2r
	VADDPS Y7, Y5, Y6  // t2i
	VSUBPS Y5, Y7, Y7  // t3r
	VSUBPS Y3, Y1, Y1  // t3i

	MOVQ R8, BX
	ADDQ AX, BX
	ADDQ R11, BX
	MOVQ R9, CX
	ADDQ AX, CX
	ADDQ R11, CX

	VADDPS  Y2, Y14, Y3
	VMOVUPS Y3, (BX)
	VADDPS  Y6, Y15, Y3
	VMOVUPS Y3, (CX)

	VSUBPS Y2, Y14, Y14
	VSUBPS Y6, Y15, Y15

	VADDPS Y7, Y0, Y2 // y1r
	VADDPS Y1, Y4, Y6 // y1i
	VSUBPS Y7, Y0, Y0 // y3r
	VSUBPS Y1, Y4, Y4 // y3i

	VMULPS  Y8, Y2, Y3
	VMULPS  Y9, Y6, Y5
	VSUBPS  Y5, Y3, Y3
	VMULPS  Y9, Y2, Y2
	VMULPS  Y8, Y6, Y6
	VADDPS  Y6, Y2, Y2
	ADDQ    R12, BX
	ADDQ    R12, CX
	VMOVUPS Y3, (BX)
	VMOVUPS Y2, (CX)

	VMULPS  Y10, Y14, Y3
	VMULPS  Y11, Y15, Y5
	VSUBPS  Y5, Y3, Y3
	VMULPS  Y11, Y14, Y14
	VMULPS  Y10, Y15, Y15
	VADDPS  Y15, Y14, Y14
	ADDQ    R12, BX
	ADDQ    R12, CX
	VMOVUPS Y3, (BX)
	VMOVUPS Y14, (CX)

	VMULPS  Y12, Y0, Y3
	VMULPS  Y13, Y4, Y5
	VSUBPS  Y5, Y3, Y3
	VMULPS  Y13, Y0, Y0
	VMULPS  Y12, Y4, Y4
	VADDPS  Y4, Y0, Y0
	ADDQ    R12, BX
	ADDQ    R12, CX
	VMOVUPS Y3, (BX)
	VMOVUPS Y0, (CX)

	ADDQ $32, R11
	CMPQ R11, R12
	JLT  qloopa

	ADDQ R12, SI
	ADDQ R12, DI
	ADDQ $4, R15
	CMPQ R15, R10
	JLT  ploopa

	VZEROUPPER
	RET

// func fft2AVX2(xr, xi, yr, yi *float32, s int)
TEXT ·fft2AVX2(SB), NOSPLIT, $0-40
	MOVQ xr+0(FP), SI
	MOVQ xi+8(FP), DI
	MOVQ yr+16(FP), R8
	MOVQ yi+24(FP), R9
	MOVQ s+32(FP), R10
	SHLQ $2, R10
	XORQ AX, AX

loop2:
	VMOVUPS (SI)(AX*1), Y0
	LEAQ    (SI)(R10*1), BX
	VMOVUPS (BX)(AX*1), Y1
	VMOVUPS (DI)(AX*1), Y2
	LEAQ    (DI)(R10*1), CX
	VMOVUPS (CX)(AX*1), Y3
	VADDPS  Y1, Y0, Y4
	VSUBPS  Y1, Y0, Y5
	VADDPS  Y3, Y2, Y6
	VSUBPS  Y3, Y2, Y7
	VMOVUPS Y4, (R8)(AX*1)
	VMOVUPS Y6, (R9)(AX*1)
	LEAQ    (R8)(R10*1), BX
	LEAQ    (R9)(R10*1), CX
	VMOVUPS Y5, (BX)(AX*1)
	VMOVUPS Y7, (CX)(AX*1)
	ADDQ    $32, AX
	CMPQ    AX, R10
	JLT     loop2

	VZEROUPPER
	RET

DATA reverse8<>+0(SB)/4, $7
DATA reverse8<>+4(SB)/4, $6
DATA reverse8<>+8(SB)/4, $5
DATA reverse8<>+12(SB)/4, $4
DATA reverse8<>+16(SB)/4, $3
DATA reverse8<>+20(SB)/4, $2
DATA reverse8<>+24(SB)/4, $1
DATA reverse8<>+28(SB)/4, $0
GLOBL reverse8<>(SB), RODATA|NOPTR, $32

// func dct4PreAVX2(re, im, in, tr, ti *float32, m int)
TEXT ·dct4PreAVX2(SB), NOSPLIT, $0-48
	MOVQ    re+0(FP), R8
	MOVQ    im+8(FP), R9
	MOVQ    in+16(FP), SI
	MOVQ    tr+24(FP), R10
	MOVQ    ti+32(FP), R11
	MOVQ    m+40(FP), CX
	VMOVDQU reverse8<>(SB), Y15
	LEAQ    -64(SI)(CX*4), DI // in + m - 16
	SHRQ    $1, CX
	SHLQ    $2, CX            // h * 4 bytes
	XORQ    AX, AX

pre:
	VMOVUPS (SI), Y0
	VMOVUPS 32(SI), Y1
	VSHUFPS $0x88, Y1, Y0, Y2
	VPERMPD $0xd8, Y2, Y2 // a
	VMOVUPS (DI), Y0
	VMOVUPS 32(DI), Y1
	VSHUFPS $0xdd, Y1, Y0, Y3
	VPERMPD $0xd8, Y3, Y3
	VPERMPS Y3, Y15, Y3 // x

	VMOVUPS (R10)(AX*1), Y4 // c
	VMOVUPS (R11)(AX*1), Y5 // s

	VMULPS  Y4, Y2, Y6
	VMULPS  Y5, Y3, Y7
	VADDPS  Y7, Y6, Y6 // a*c + x*s
	VMULPS  Y5, Y2, Y8
	VMULPS  Y4, Y3, Y9
	VSUBPS  Y9, Y8, Y8 // a*s - x*c
	VMOVUPS Y6, (R8)(AX*1)
	VMOVUPS Y8, (R9)(AX*1)

	ADDQ $64, SI
	SUBQ $64, DI
	ADDQ $32, AX
	CMPQ AX, CX
	JLT  pre

	VZEROUPPER
	RET

// func dct4PostAVX2(u, re, im, tr, ti *float32, m int)
TEXT ·dct4PostAVX2(SB), NOSPLIT, $0-48
	MOVQ    u+0(FP), DI
	MOVQ    re+8(FP), R8
	MOVQ    im+16(FP), R9
	MOVQ    tr+24(FP), R10
	MOVQ    ti+32(FP), R11
	MOVQ    m+40(FP), CX
	VMOVDQU reverse8<>(SB), Y15
	LEAQ    -64(DI)(CX*4), SI // u + m - 16 (block B)
	SHRQ    $1, CX
	SHLQ    $2, CX            // h bytes
	LEAQ    -32(CX), DX       // mirror chunk byte offset (h - 8)
	MOVQ    CX, BX
	SHRQ    $1, BX            // h/2 bytes
	XORQ    AX, AX

post:
	VMOVUPS (R8)(AX*1), Y0
	VMOVUPS (R9)(AX*1), Y1
	VMOVUPS (R10)(AX*1), Y2
	VMOVUPS (R11)(AX*1), Y3
	VMULPS  Y2, Y0, Y4
	VMULPS  Y3, Y1, Y5
	VSUBPS  Y5, Y4, Y4 // E_A
	VMULPS  Y3, Y0, Y5
	VMULPS  Y2, Y1, Y6
	VADDPS  Y6, Y5, Y5 // O_A

	VMOVUPS (R8)(DX*1), Y0
	VMOVUPS (R9)(DX*1), Y1
	VMOVUPS (R10)(DX*1), Y2
	VMOVUPS (R11)(DX*1), Y3
	VMULPS  Y2, Y0, Y6
	VMULPS  Y3, Y1, Y7
	VSUBPS  Y7, Y6, Y6 // E_B
	VMULPS  Y3, Y0, Y7
	VMULPS  Y2, Y1, Y8
	VADDPS  Y8, Y7, Y7 // O_B

	VPERMPS Y7, Y15, Y7 // reverse O_B
	VPERMPS Y5, Y15, Y5 // reverse O_A

	VUNPCKLPS  Y7, Y4, Y8
	VUNPCKHPS  Y7, Y4, Y9
	VPERM2F128 $0x20, Y9, Y8, Y10
	VPERM2F128 $0x31, Y9, Y8, Y11
	VMOVUPS    Y10, (DI)
	VMOVUPS    Y11, 32(DI)

	VUNPCKLPS  Y5, Y6, Y8
	VUNPCKHPS  Y5, Y6, Y9
	VPERM2F128 $0x20, Y9, Y8, Y10
	VPERM2F128 $0x31, Y9, Y8, Y11
	VMOVUPS    Y10, (SI)
	VMOVUPS    Y11, 32(SI)

	ADDQ $64, DI
	SUBQ $64, SI
	ADDQ $32, AX
	SUBQ $32, DX
	CMPQ AX, BX
	JLT  post

	VZEROUPPER
	RET

DATA invScale<>+0(SB)/4, $0x38000000
GLOBL invScale<>(SB), RODATA|NOPTR, $4

// func qmfAnaWindowAVX2(u, x, w *float32)
TEXT ·qmfAnaWindowAVX2(SB), NOSPLIT, $0-24
	MOVQ u+0(FP), DI
	MOVQ x+8(FP), SI
	MOVQ w+16(FP), DX
	MOVQ $8, CX

anaw:
	VMOVUPS (SI), Y0
	VMULPS  (DX), Y0, Y0
	VMOVUPS 256(SI), Y1
	VMULPS  256(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS 512(SI), Y1
	VMULPS  512(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS 768(SI), Y1
	VMULPS  768(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS 1024(SI), Y1
	VMULPS  1024(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS Y0, (DI)
	ADDQ    $32, SI
	ADDQ    $32, DX
	ADDQ    $32, DI
	DECQ    CX
	JNZ     anaw

	VZEROUPPER
	RET

// func qmfSynWindowAVX2(out, v, w *float32)
TEXT ·qmfSynWindowAVX2(SB), NOSPLIT, $0-24
	MOVQ         out+0(FP), DI
	MOVQ         v+8(FP), SI
	MOVQ         w+16(FP), DX
	VBROADCASTSS invScale<>(SB), Y15
	MOVQ         $8, CX

synw:
	VMOVUPS (SI), Y0
	VMULPS  (DX), Y0, Y0
	VMOVUPS 768(SI), Y1
	VMULPS  256(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS 1024(SI), Y1
	VMULPS  512(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS 1792(SI), Y1
	VMULPS  768(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS 2048(SI), Y1
	VMULPS  1024(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS 2816(SI), Y1
	VMULPS  1280(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS 3072(SI), Y1
	VMULPS  1536(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS 3840(SI), Y1
	VMULPS  1792(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS 4096(SI), Y1
	VMULPS  2048(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS 4864(SI), Y1
	VMULPS  2304(DX), Y1, Y1
	VADDPS  Y1, Y0, Y0
	VMULPS  Y15, Y0, Y0
	VMOVUPS Y0, (DI)
	ADDQ    $32, SI
	ADDQ    $32, DX
	ADDQ    $32, DI
	DECQ    CX
	JNZ     synw

	VZEROUPPER
	RET

DATA dup4<>+0(SB)/4, $0
DATA dup4<>+4(SB)/4, $0
DATA dup4<>+8(SB)/4, $1
DATA dup4<>+12(SB)/4, $1
DATA dup4<>+16(SB)/4, $2
DATA dup4<>+20(SB)/4, $2
DATA dup4<>+24(SB)/4, $3
DATA dup4<>+28(SB)/4, $3
GLOBL dup4<>(SB), RODATA|NOPTR, $32

// CMULAVX2 sets dst = a * x for four interleaved complex values, a and x
// in registers, using Y14 and Y15 as scratch.
#define CMULAVX2(a, x, dst) \
	VMOVSLDUP a, Y14 \
	VMOVSHDUP a, Y15 \
	VMULPS    x, Y14, Y14 \
	VPERMILPS $0xb1, x, dst \
	VMULPS    dst, Y15, Y15 \
	VADDSUBPS Y15, Y14, dst

// func sbrHFRowAVX2(dst, x0, x1, x2, a0, a1 *complex64, n int)
TEXT ·sbrHFRowAVX2(SB), NOSPLIT, $0-56
	MOVQ dst+0(FP), DI
	MOVQ x0+8(FP), SI
	MOVQ x1+16(FP), R8
	MOVQ x2+24(FP), R9
	MOVQ a0+32(FP), R10
	MOVQ a1+40(FP), R11
	MOVQ n+48(FP), CX
	SHRQ $2, CX

hfrow:
	VMOVUPS (R10), Y0
	VMOVUPS (R8), Y1
	CMULAVX2(Y0, Y1, Y2)
	VMOVUPS (R11), Y0
	VMOVUPS (R9), Y1
	CMULAVX2(Y0, Y1, Y3)
	VMOVUPS (SI), Y4
	VADDPS  Y2, Y4, Y4
	VADDPS  Y3, Y4, Y4
	VMOVUPS Y4, (DI)
	ADDQ    $32, DI
	ADDQ    $32, SI
	ADDQ    $32, R8
	ADDQ    $32, R9
	ADDQ    $32, R10
	ADDQ    $32, R11
	DECQ    CX
	JNZ     hfrow

	VZEROUPPER
	RET

// func sbrGainRowAVX2(dst, x *complex64, gain, nq *float32, noise *complex64, n int)
TEXT ·sbrGainRowAVX2(SB), NOSPLIT, $0-48
	MOVQ    dst+0(FP), DI
	MOVQ    x+8(FP), SI
	MOVQ    gain+16(FP), R8
	MOVQ    nq+24(FP), R9
	MOVQ    noise+32(FP), R10
	MOVQ    n+40(FP), CX
	SHRQ    $2, CX
	VMOVDQU dup4<>(SB), Y13

gainrow:
	VBROADCASTF128 (R8), Y0
	VPERMPS        Y0, Y13, Y0
	VBROADCASTF128 (R9), Y1
	VPERMPS        Y1, Y13, Y1
	VMULPS         (SI), Y0, Y2
	VMULPS         (R10), Y1, Y3
	VADDPS         Y3, Y2, Y2
	VMOVUPS        Y2, (DI)
	ADDQ           $32, DI
	ADDQ           $32, SI
	ADDQ           $16, R8
	ADDQ           $16, R9
	ADDQ           $32, R10
	DECQ           CX
	JNZ            gainrow

	VZEROUPPER
	RET

#define PSSTAGEAVX2(w, qoff, aoff) \
	VMOVUPS        (w), Y4 \
	VMOVUPS        qoff(R12), Y5 \
	CMULAVX2(Y5, Y4, Y6) \
	VBROADCASTF128 aoff(R13), Y7 \
	VPERMPS        Y7, Y13, Y7 \
	VMULPS         Y7, Y6, Y8 \
	VADDPS         Y8, Y2, Y9 \
	VMOVUPS        Y9, (w) \
	VMULPS         Y7, Y9, Y10 \
	VSUBPS         Y10, Y6, Y2

// func psAllpassRowAVX2(d, x, in2, w0, w1, w2, c *complex64, a, r *float32, n int)
TEXT ·psAllpassRowAVX2(SB), NOSPLIT, $0-80
	MOVQ    d+0(FP), DI
	MOVQ    x+8(FP), SI
	MOVQ    in2+16(FP), R8
	MOVQ    w0+24(FP), R9
	MOVQ    w1+32(FP), R10
	MOVQ    w2+40(FP), R11
	MOVQ    c+48(FP), R12
	MOVQ    a+56(FP), R13
	MOVQ    r+64(FP), DX
	MOVQ    n+72(FP), CX
	SHRQ    $2, CX
	VMOVDQU dup4<>(SB), Y13

aprow:
	VMOVUPS (R8), Y0
	VMOVUPS (R12), Y1
	CMULAVX2(Y1, Y0, Y2)
	VMOVUPS (SI), Y3
	VMOVUPS Y3, (R8)
	PSSTAGEAVX2(R9, 400, 0)
	PSSTAGEAVX2(R10, 800, 200)
	PSSTAGEAVX2(R11, 1200, 400)
	VBROADCASTF128 (DX), Y7
	VPERMPS        Y7, Y13, Y7
	VMULPS         Y7, Y2, Y2
	VMOVUPS        Y2, (DI)
	ADDQ           $32, DI
	ADDQ           $32, SI
	ADDQ           $32, R8
	ADDQ           $32, R9
	ADDQ           $32, R10
	ADDQ           $32, R11
	ADDQ           $32, R12
	ADDQ           $16, R13
	ADDQ           $16, DX
	DECQ           CX
	JNZ            aprow

	VZEROUPPER
	RET

#define HYBTAPAVX2(foff, boff) \
	VBROADCASTSD foff(DX), Y1 \
	VMOVUPS      boff(SI), Y2 \
	CMULAVX2(Y1, Y2, Y3) \
	VADDPS       Y3, Y0, Y0

// func psHybridFIRAVX2(out, buf, flt *complex64, n int)
TEXT ·psHybridFIRAVX2(SB), NOSPLIT, $0-32
	MOVQ out+0(FP), DI
	MOVQ buf+8(FP), SI
	MOVQ flt+16(FP), DX
	MOVQ n+24(FP), CX
	SHRQ $2, CX

hybfir:
	VXORPS Y0, Y0, Y0
	HYBTAPAVX2(0, 96)
	HYBTAPAVX2(8, 88)
	HYBTAPAVX2(16, 80)
	HYBTAPAVX2(24, 72)
	HYBTAPAVX2(32, 64)
	HYBTAPAVX2(40, 56)
	HYBTAPAVX2(48, 48)
	HYBTAPAVX2(56, 40)
	HYBTAPAVX2(64, 32)
	HYBTAPAVX2(72, 24)
	HYBTAPAVX2(80, 16)
	HYBTAPAVX2(88, 8)
	HYBTAPAVX2(96, 0)
	VMOVUPS Y0, (DI)
	ADDQ    $32, DI
	ADDQ    $32, SI
	DECQ    CX
	JNZ     hybfir

	VZEROUPPER
	RET

#define MIXCOEFAVX2(off, dst) \
	VMOVUPS off(R11), dst \
	VMULPS  Y12, dst, dst \
	VADDPS  off(R10), dst, dst

// func psMixRowAVX2(l, r, s, d, hf, hd *complex64, t float32, n int)
TEXT ·psMixRowAVX2(SB), NOSPLIT, $0-64
	MOVQ         l+0(FP), DI
	MOVQ         r+8(FP), SI
	MOVQ         s+16(FP), R8
	MOVQ         d+24(FP), R9
	MOVQ         hf+32(FP), R10
	MOVQ         hd+40(FP), R11
	VBROADCASTSS t+48(FP), Y12
	MOVQ         n+56(FP), CX
	SHRQ         $2, CX

mixrow:
	MIXCOEFAVX2(0, Y0)
	MIXCOEFAVX2(728, Y1)
	MIXCOEFAVX2(1456, Y2)
	MIXCOEFAVX2(2184, Y3)
	VMOVUPS (R8), Y8
	VMOVUPS (R9), Y9
	CMULAVX2(Y0, Y8, Y4)
	CMULAVX2(Y2, Y9, Y5)
	VADDPS  Y5, Y4, Y4
	VMOVUPS Y4, (DI)
	CMULAVX2(Y1, Y8, Y6)
	CMULAVX2(Y3, Y9, Y7)
	VADDPS  Y7, Y6, Y6
	VMOVUPS Y6, (SI)
	ADDQ    $32, DI
	ADDQ    $32, SI
	ADDQ    $32, R8
	ADDQ    $32, R9
	ADDQ    $32, R10
	ADDQ    $32, R11
	DECQ    CX
	JNZ     mixrow

	VZEROUPPER
	RET

// func qmfAnaPreAVX2(re, im, u, tw *float32)
TEXT ·qmfAnaPreAVX2(SB), NOSPLIT, $0-32
	MOVQ re+0(FP), DI
	MOVQ im+8(FP), BX
	MOVQ u+16(FP), SI
	MOVQ tw+24(FP), DX
	MOVQ $4, CX

anapre:
	VMOVUPS (SI), Y0
	VMOVUPS 32(SI), Y1
	VSHUFPS $0x88, Y1, Y0, Y2
	VPERMPD $0xd8, Y2, Y2
	VSHUFPS $0xdd, Y1, Y0, Y3
	VPERMPD $0xd8, Y3, Y3
	VMOVUPS (DX), Y4
	VMOVUPS 128(DX), Y5
	VMULPS  Y2, Y4, Y6
	VMULPS  Y3, Y5, Y7
	VSUBPS  Y7, Y6, Y6
	VMOVUPS Y6, (DI)
	VMULPS  Y3, Y4, Y8
	VMULPS  Y2, Y5, Y9
	VADDPS  Y9, Y8, Y8
	VMOVUPS Y8, (BX)
	ADDQ    $32, DI
	ADDQ    $32, BX
	ADDQ    $64, SI
	ADDQ    $32, DX
	DECQ    CX
	JNZ     anapre

	VZEROUPPER
	RET

// func qmfAnaPostAVX2(out *complex64, or, oi, tw *float32)
TEXT ·qmfAnaPostAVX2(SB), NOSPLIT, $0-32
	MOVQ    out+0(FP), DI
	MOVQ    or+8(FP), R8
	MOVQ    oi+16(FP), R9
	MOVQ    tw+24(FP), DX
	LEAQ    96(R8), R10
	LEAQ    96(R9), R11
	VMOVDQU reverse8<>(SB), Y15
	MOVQ    $4, CX

anapost:
	VMOVUPS (R8), Y0
	VMOVUPS (R9), Y1
	VMOVUPS (R10), Y2
	VPERMPS Y2, Y15, Y2
	VMOVUPS (R11), Y3
	VPERMPS Y3, Y15, Y3
	VADDPS  Y2, Y0, Y4
	VSUBPS  Y3, Y1, Y5
	VSUBPS  Y2, Y0, Y6
	VADDPS  Y3, Y1, Y7
	VMOVUPS 256(DX), Y8
	VMOVUPS 384(DX), Y9
	VMOVUPS 512(DX), Y10
	VMOVUPS 640(DX), Y11
	VMULPS  Y4, Y8, Y0
	VMULPS  Y5, Y9, Y1
	VSUBPS  Y1, Y0, Y0
	VMULPS  Y6, Y10, Y2
	VMULPS  Y7, Y11, Y3
	VSUBPS  Y3, Y2, Y2
	VADDPS  Y2, Y0, Y0
	VMULPS  Y5, Y8, Y1
	VMULPS  Y4, Y9, Y2
	VADDPS  Y2, Y1, Y1
	VMULPS  Y7, Y10, Y2
	VMULPS  Y6, Y11, Y3
	VADDPS  Y3, Y2, Y2
	VADDPS  Y2, Y1, Y1
	VUNPCKLPS  Y1, Y0, Y2
	VUNPCKHPS  Y1, Y0, Y3
	VPERM2F128 $0x20, Y3, Y2, Y4
	VPERM2F128 $0x31, Y3, Y2, Y5
	VMOVUPS    Y4, (DI)
	VMOVUPS    Y5, 32(DI)
	ADDQ       $64, DI
	ADDQ       $32, R8
	ADDQ       $32, R9
	SUBQ       $32, R10
	SUBQ       $32, R11
	ADDQ       $32, DX
	DECQ       CX
	JNZ        anapost

	VZEROUPPER
	RET

DATA altSign<>+0(SB)/4, $0
DATA altSign<>+4(SB)/4, $0x80000000
DATA altSign<>+8(SB)/4, $0
DATA altSign<>+12(SB)/4, $0x80000000
DATA altSign<>+16(SB)/4, $0
DATA altSign<>+20(SB)/4, $0x80000000
DATA altSign<>+24(SB)/4, $0
DATA altSign<>+28(SB)/4, $0x80000000
GLOBL altSign<>(SB), RODATA|NOPTR, $32

// func qmfSynPreAVX2(re, im *float32, x *complex64)
TEXT ·qmfSynPreAVX2(SB), NOSPLIT, $0-24
	MOVQ    re+0(FP), DI
	MOVQ    im+8(FP), BX
	MOVQ    x+16(FP), SI
	LEAQ    448(SI), R10
	VMOVDQU reverse8<>(SB), Y15
	MOVQ    $8, CX

synpre:
	VMOVUPS (SI), Y0
	VMOVUPS 32(SI), Y1
	VSHUFPS $0x88, Y1, Y0, Y2
	VPERMPD $0xd8, Y2, Y2
	VMOVUPS Y2, (DI)
	VMOVUPS (R10), Y0
	VMOVUPS 32(R10), Y1
	VSHUFPS $0xdd, Y1, Y0, Y3
	VPERMPD $0xd8, Y3, Y3
	VPERMPS Y3, Y15, Y3
	VMOVUPS Y3, (BX)
	ADDQ    $32, DI
	ADDQ    $32, BX
	ADDQ    $64, SI
	SUBQ    $64, R10
	DECQ    CX
	JNZ     synpre

	VZEROUPPER
	RET

// func qmfSynPostAVX2(v, c, s *float32)
TEXT ·qmfSynPostAVX2(SB), NOSPLIT, $0-24
	MOVQ    v+0(FP), DI
	MOVQ    c+8(FP), DX
	MOVQ    s+16(FP), BX
	LEAQ    480(DI), R8
	VMOVDQU reverse8<>(SB), Y15
	VMOVUPS altSign<>(SB), Y14
	MOVQ    $8, CX

synpost:
	VMOVUPS (DX), Y0
	VMOVUPS (BX), Y1
	VXORPS  Y14, Y1, Y1
	VSUBPS  Y0, Y1, Y2
	VMOVUPS Y2, (DI)
	VADDPS  Y1, Y0, Y3
	VPERMPS Y3, Y15, Y3
	VMOVUPS Y3, (R8)
	ADDQ    $32, DI
	ADDQ    $32, DX
	ADDQ    $32, BX
	SUBQ    $32, R8
	DECQ    CX
	JNZ     synpost

	VZEROUPPER
	RET

#define COVLOAD(lo, hi, re, im) \
	VCVTPS2PD lo, Y14 \
	VCVTPS2PD hi, Y15 \
	VUNPCKLPD Y15, Y14, re \
	VUNPCKHPD Y15, Y14, im

#define COVTERM(a, b, c, d, op, acc) \
	VMULPD a, b, Y14 \
	VMULPD c, d, Y15 \
	op     Y15, Y14, Y14 \
	VADDPD Y14, acc, acc

// func sbrCovAVX2(cov *float64, x *complex64, n, lf int)
TEXT ·sbrCovAVX2(SB), NOSPLIT, $0-32
	MOVQ cov+0(FP), DI
	MOVQ x+8(FP), SI
	MOVQ n+16(FP), CX
	MOVQ lf+24(FP), R10
	ADDQ $6, R10
	SHRQ $2, CX

covgroup:
	MOVQ   SI, R8
	COVLOAD((R8), 16(R8), Y10, Y11)
	COVLOAD(256(R8), 272(R8), Y8, Y9)
	ADDQ   $512, R8
	VXORPD Y0, Y0, Y0
	VXORPD Y1, Y1, Y1
	VXORPD Y2, Y2, Y2
	VXORPD Y3, Y3, Y3
	VXORPD Y4, Y4, Y4
	VXORPD Y5, Y5, Y5
	VXORPD Y6, Y6, Y6
	VXORPD Y7, Y7, Y7
	MOVQ   R10, R9

covrow:
	COVLOAD((R8), 16(R8), Y12, Y13)
	COVTERM(Y12, Y8, Y13, Y9, VADDPD, Y0)
	COVTERM(Y13, Y8, Y12, Y9, VSUBPD, Y1)
	COVTERM(Y12, Y10, Y13, Y11, VADDPD, Y2)
	COVTERM(Y13, Y10, Y12, Y11, VSUBPD, Y3)
	COVTERM(Y8, Y8, Y9, Y9, VADDPD, Y4)
	COVTERM(Y8, Y10, Y9, Y11, VADDPD, Y5)
	COVTERM(Y9, Y10, Y8, Y11, VSUBPD, Y6)
	COVTERM(Y10, Y10, Y11, Y11, VADDPD, Y7)
	VMOVAPD Y8, Y10
	VMOVAPD Y9, Y11
	VMOVAPD Y12, Y8
	VMOVAPD Y13, Y9
	ADDQ    $256, R8
	DECQ    R9
	JNZ     covrow

	VPERMPD $0xd8, Y0, Y0
	VMOVUPD Y0, (DI)
	VPERMPD $0xd8, Y1, Y1
	VMOVUPD Y1, 256(DI)
	VPERMPD $0xd8, Y2, Y2
	VMOVUPD Y2, 512(DI)
	VPERMPD $0xd8, Y3, Y3
	VMOVUPD Y3, 768(DI)
	VPERMPD $0xd8, Y4, Y4
	VMOVUPD Y4, 1024(DI)
	VPERMPD $0xd8, Y5, Y5
	VMOVUPD Y5, 1280(DI)
	VPERMPD $0xd8, Y6, Y6
	VMOVUPD Y6, 1536(DI)
	VPERMPD $0xd8, Y7, Y7
	VMOVUPD Y7, 1792(DI)
	ADDQ    $32, DI
	ADDQ    $32, SI
	DECQ    CX
	JNZ     covgroup

	VZEROUPPER
	RET

// func sbrSmoothRowAVX2(dst, r0, r1, r2, r3, r4, h *float32, n int)
TEXT ·sbrSmoothRowAVX2(SB), NOSPLIT, $0-64
	MOVQ         dst+0(FP), DI
	MOVQ         r0+8(FP), SI
	MOVQ         r1+16(FP), R8
	MOVQ         r2+24(FP), R9
	MOVQ         r3+32(FP), R10
	MOVQ         r4+40(FP), R11
	MOVQ         h+48(FP), DX
	MOVQ         n+56(FP), CX
	VBROADCASTSS (DX), Y8
	VBROADCASTSS 4(DX), Y9
	VBROADCASTSS 8(DX), Y10
	VBROADCASTSS 12(DX), Y11
	VBROADCASTSS 16(DX), Y12
	SHRQ         $3, CX

smooth:
	VMULPS  (SI), Y8, Y0
	VMULPS  (R8), Y9, Y1
	VADDPS  Y1, Y0, Y0
	VMULPS  (R9), Y10, Y1
	VADDPS  Y1, Y0, Y0
	VMULPS  (R10), Y11, Y1
	VADDPS  Y1, Y0, Y0
	VMULPS  (R11), Y12, Y1
	VADDPS  Y1, Y0, Y0
	VMOVUPS Y0, (DI)
	ADDQ    $32, DI
	ADDQ    $32, SI
	ADDQ    $32, R8
	ADDQ    $32, R9
	ADDQ    $32, R10
	ADDQ    $32, R11
	DECQ    CX
	JNZ     smooth

	VZEROUPPER
	RET

// func winAddAVX2(d, a, s, w *float32, n int)
TEXT ·winAddAVX2(SB), NOSPLIT, $0-40
	MOVQ d+0(FP), DI
	MOVQ a+8(FP), SI
	MOVQ s+16(FP), DX
	MOVQ w+24(FP), R8
	MOVQ n+32(FP), CX
	MOVQ CX, BX
	SHRQ $3, CX
	JZ   winadd4

winadd8:
	VMOVUPS (DX), Y0
	VMULPS  (R8), Y0, Y0
	VMOVUPS (SI), Y1
	VADDPS  Y0, Y1, Y1
	VMOVUPS Y1, (DI)
	ADDQ    $32, DI
	ADDQ    $32, SI
	ADDQ    $32, DX
	ADDQ    $32, R8
	DECQ    CX
	JNZ     winadd8

winadd4:
	TESTQ   $4, BX
	JZ      winadddone
	VMOVUPS (DX), X0
	VMULPS  (R8), X0, X0
	VMOVUPS (SI), X1
	VADDPS  X0, X1, X1
	VMOVUPS X1, (DI)

winadddone:
	VZEROUPPER
	RET

// func winSubAVX2(d, a, s, w *float32, n int)
TEXT ·winSubAVX2(SB), NOSPLIT, $0-40
	MOVQ d+0(FP), DI
	MOVQ a+8(FP), SI
	MOVQ s+16(FP), DX
	MOVQ w+24(FP), R8
	MOVQ n+32(FP), CX
	MOVQ CX, BX
	SHRQ $3, CX
	JZ   winsub4

winsub8:
	VMOVUPS (DX), Y0
	VMULPS  (R8), Y0, Y0
	VMOVUPS (SI), Y1
	VSUBPS  Y0, Y1, Y1
	VMOVUPS Y1, (DI)
	ADDQ    $32, DI
	ADDQ    $32, SI
	ADDQ    $32, DX
	ADDQ    $32, R8
	DECQ    CX
	JNZ     winsub8

winsub4:
	TESTQ   $4, BX
	JZ      winsubdone
	VMOVUPS (DX), X0
	VMULPS  (R8), X0, X0
	VMOVUPS (SI), X1
	VSUBPS  X0, X1, X1
	VMOVUPS X1, (DI)

winsubdone:
	VZEROUPPER
	RET

// func winSubRevAVX2(d, a, s, w *float32, n int)
TEXT ·winSubRevAVX2(SB), NOSPLIT, $0-40
	MOVQ d+0(FP), DI
	MOVQ a+8(FP), SI
	MOVQ s+16(FP), DX
	MOVQ w+24(FP), R8
	MOVQ n+32(FP), CX
	MOVQ CX, BX
	SHRQ $3, CX
	LEAQ    -32(DX)(BX*4), DX
	VMOVDQU reverse8<>(SB), Y15
	TESTQ   CX, CX
	JZ      winrev4

winrev8:
	VMOVUPS (DX), Y0
	VPERMPS Y0, Y15, Y0
	VMULPS  (R8), Y0, Y0
	VMOVUPS (SI), Y1
	VSUBPS  Y0, Y1, Y1
	VMOVUPS Y1, (DI)
	ADDQ    $32, DI
	ADDQ    $32, SI
	SUBQ    $32, DX
	ADDQ    $32, R8
	DECQ    CX
	JNZ     winrev8

winrev4:
	TESTQ     $4, BX
	JZ        winrevdone
	VMOVUPS   16(DX), X0
	VPERMILPS $0x1b, X0, X0
	VMULPS    (R8), X0, X0
	VMOVUPS   (SI), X1
	VSUBPS    X0, X1, X1
	VMOVUPS   X1, (DI)

winrevdone:
	VZEROUPPER
	RET

// func interleave2AVX2(dst, a, b *float32, n int)
TEXT ·interleave2AVX2(SB), NOSPLIT, $0-32
	MOVQ dst+0(FP), DI
	MOVQ a+8(FP), SI
	MOVQ b+16(FP), DX
	MOVQ n+24(FP), CX
	SHRQ $3, CX

ilv2:
	VMOVUPS    (SI), Y0
	VMOVUPS    (DX), Y1
	VUNPCKLPS  Y1, Y0, Y2
	VUNPCKHPS  Y1, Y0, Y3
	VPERM2F128 $0x20, Y3, Y2, Y4
	VPERM2F128 $0x31, Y3, Y2, Y5
	VMOVUPS    Y4, (DI)
	VMOVUPS    Y5, 32(DI)
	ADDQ       $64, DI
	ADDQ       $32, SI
	ADDQ       $32, DX
	DECQ       CX
	JNZ        ilv2

	VZEROUPPER
	RET
