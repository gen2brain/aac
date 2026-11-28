//go:build noasm || (!amd64 && !(arm64 && go1.27) && !(riscv64 && riscv64.rva23u64 && go1.26))

package aac

func dspInit() {}
