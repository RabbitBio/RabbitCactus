CC ?= gcc
ISA ?= native
UNAME_M := $(shell uname -m)
ifeq ($(UNAME_M),aarch64)
  ARMV9_CPU_FLAGS := $(shell $(CC) -mcpu=hip12 -x c -c /dev/null -o /dev/null 2>/dev/null && echo -mcpu=hip12 || echo -march=armv9-a+sve2)
  ifeq ($(ISA),armv9)
    ISA_FLAGS := $(ARMV9_CPU_FLAGS)
  else ifeq ($(ISA),armv9-nosme)
    ISA_FLAGS := $(ARMV9_CPU_FLAGS)
  else ifeq ($(ISA),armv8)
    ISA_FLAGS := -march=armv8.2-a+dotprod
  else ifeq ($(ISA),scalar)
    ISA_FLAGS := -march=armv8-a
  else
    ISA_FLAGS := -mcpu=native
  endif
else
  ifeq ($(ISA),scalar)
    ISA_FLAGS := -mno-sse3
  else ifeq ($(ISA),avx2)
    ISA_FLAGS := -mavx2 -mbmi2 -mpopcnt
  else
    ISA_FLAGS := -march=native
  endif
endif

EXTRA_CFLAGS ?=
CFLAGS ?= -O3 $(ISA_FLAGS) -DZSTD_MULTITHREAD -pthread -DNDEBUG -fPIC -w $(EXTRA_CFLAGS)
AR ?= ar

.PHONY: all clean

all: libzstd.a

zstd.o: zstd.c zstd.h zstd_errors.h
	$(CC) $(CFLAGS) -c zstd.c -o zstd.o

libzstd.a: zstd.o
	rm -f $@
	$(AR) rcs $@ zstd.o

clean:
	rm -f zstd.o libzstd.a
