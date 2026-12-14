DEST_DIR = ~/bin

CC     ?= cc
CFLAGS  = -O3 -Wall -Wextra -Wno-unused-parameter -DHAVE_KALLOC

#  SIMD flags for ksw2: SSE4.1 on x86-64, NEON (via sse2neon) on ARM

ARCH := $(shell uname -m)
ifneq (,$(filter x86_64 amd64 i386 i686,$(ARCH)))
  SIMD = -msse4.1
else ifneq (,$(filter arm64 aarch64,$(ARCH)))
  SIMD = -D__SSE2__ -fsigned-char -Isimd
else
  $(error Unsupported architecture $(ARCH))
endif

ALL = TEaln TEano TEkit

all: $(ALL)

SRC = misc.c gdb.c ONElib.c ksw2_extz2_sse.c kalloc.c
HDR = misc.h gdb.h ONElib.h ksw2.h kalloc.h ketopt.h

TEaln: TEaln.c $(SRC) $(HDR)
	$(CC) $(CFLAGS) $(SIMD) -o TEaln TEaln.c $(SRC) -lpthread -lz -lm

TEano: TEano.c misc.c gdb.c ONElib.c misc.h gdb.h ONElib.h ketopt.h
	$(CC) $(CFLAGS) $(SIMD) -o TEano TEano.c misc.c gdb.c ONElib.c -lpthread -lz -lm

TEkit: TEkit.c misc.c gdb.c ONElib.c misc.h gdb.h ONElib.h ketopt.h
	$(CC) $(CFLAGS) $(SIMD) -o TEkit TEkit.c misc.c gdb.c ONElib.c -lpthread -lz -lm

clean:
	rm -f $(ALL)

install:
	mkdir -p $(DEST_DIR)
	cp -f $(ALL) $(DEST_DIR)

.PHONY: all clean install
