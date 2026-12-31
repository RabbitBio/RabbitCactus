CXX ?= g++
AR  ?= ar
ISA ?= native
UNAME_M := $(shell uname -m)

ifeq ($(UNAME_M),aarch64)
  ARMV9_CPU_FLAGS := $(shell $(CXX) -mcpu=hip12 -x c++ -c /dev/null -o /dev/null 2>/dev/null && echo -mcpu=hip12 || echo -march=armv9-a+sve2)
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
    ISA_FLAGS := -mavx2 -mfma -mbmi2 -mpopcnt
  else
    ISA_FLAGS := -march=native
  endif
endif

EXTRA_CXXFLAGS ?=
EXTRA_LDFLAGS  ?=
CXXFLAGS ?= -O3 -std=c++17 -fopenmp $(ISA_FLAGS) -fPIC -DNDEBUG -I../../include $(EXTRA_CXXFLAGS)
LDFLAGS  ?= -fopenmp $(EXTRA_LDFLAGS)

RED_CORE_SRCS := \
    src/exception/FileDoesNotExistException.cpp \
    src/exception/InvalidInputException.cpp \
    src/exception/InvalidOperationException.cpp \
    src/exception/InvalidOrderOfOperationsException.cpp \
    src/exception/InvalidScoreException.cpp \
    src/exception/InvalidStateException.cpp \
    src/utility/EmptyLocation.cpp \
    src/utility/Location.cpp \
    src/utility/Util.cpp \
    src/nonltr/ChromDetectorMaxima.cpp \
    src/nonltr/ChromListMaker.cpp \
    src/nonltr/Chromosome.cpp \
    src/nonltr/ChromosomeOneDigit.cpp \
    src/nonltr/ChromosomeRandom.cpp \
    src/nonltr/DetectorMaxima.cpp \
    src/nonltr/HMM.cpp \
    src/nonltr/LocationList.cpp \
    src/nonltr/LocationListCollection.cpp \
    src/nonltr/Scanner.cpp \
    src/nonltr/Scorer.cpp \
    src/nonltr/SketchMasker.cpp \
    src/nonltr/TableBuilder.cpp \
    src/nonltr/Trainer.cpp \
    rc_red_engine.cpp

RED_CORE_OBJS := $(RED_CORE_SRCS:.cpp=.o)
MAIN_OBJ      := rc_red_main.o

.PHONY: all clean

all: librc_red.a rabbit-red

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

librc_red.a: $(RED_CORE_OBJS)
	rm -f $@
	$(AR) rcs $@ $(RED_CORE_OBJS)

rabbit-red: $(MAIN_OBJ) librc_red.a
	$(CXX) $(CXXFLAGS) $(MAIN_OBJ) librc_red.a -o $@ $(LDFLAGS)

clean:
	rm -f $(RED_CORE_OBJS) $(MAIN_OBJ) librc_red.a rabbit-red
