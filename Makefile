
.PHONY: all static debug test clean

VERSION=2.2

EIGEN_INC=/usr/local/include/eigen
BOOST_INC=/usr/local/include/boost
BOOST_LIB=/usr/local/lib
SPECTRA_INC=spectra/include

# Current versions of Boost and Eigen need at least C++14. Older compilers
# can use, e.g., make CXXSTD=c++11 together with older versions of the
# libraries.
CXXSTD=c++14

all: flashpca
static: flashpca_x86-64

OBJ = \
   randompca.o \
   flashpca.o \
   svdwide.o \
   svdtall.o \
   data.o \
   bedops.o \
   util.o

CXXFLAGS += -I${SPECTRA_INC} -I${BOOST_INC} -I${EIGEN_INC}

UNAME := $(shell uname)
ARCH := $(shell uname -m)
ifeq ($(UNAME), Darwin)
	CXXFLAGS += -DEIGEN_DONT_PARALLELIZE -std=$(CXXSTD)
	# (clang rejects -msse2 on Apple Silicon)
	ifeq ($(ARCH), x86_64)
		CXXFLAGS += -msse2
	endif
	BOOST = ${BOOST_LIB}/libboost_program_options.a
	# Apple's compiler supports OpenMP but doesn't come with the runtime
	# library. If libomp is installed (e.g., "brew install libomp"),
	# flashpca is built multi-threaded; otherwise it uses a single thread.
	# Set LIBOMP to where it is installed, or to nothing to not use it.
	LIBOMP ?= $(shell brew --prefix libomp 2>/dev/null)
	ifneq ($(wildcard $(LIBOMP)/include/omp.h),)
		CXXFLAGS += -Xclang -fopenmp -I$(LIBOMP)/include
		OMPLIBS = -L$(LIBOMP)/lib -lomp
	endif
else
	CXXFLAGS += -march=native -std=$(CXXSTD) -fopenmp
	BOOST = -L${BOOST_LIB} -lboost_program_options
endif


# -ffast-math lets the compiler reorder floating point arithmetic, but it
# mustn't assume that there are no NaNs (-fno-finite-math-only): SNPs that are
# missing in all samples have a NaN mean and standard deviation.
debug: LDFLAGS = $(BOOST) $(OMPLIBS)
debug: CXXFLAGS += -O0 -ggdb3 -DVERSION=\"$(VERSION)\"
debug: $(OBJ)
	$(CXX) $(CXXFLAGS) -o flashpca $^ $(LDFLAGS)

flashpca: LDFLAGS = $(BOOST) $(OMPLIBS)
flashpca: CXXFLAGS += -O3 -DNDEBUG -DVERSION=\"$(VERSION)\" \
   -funroll-loops -ftree-vectorize -ffast-math -fno-finite-math-only
flashpca: $(OBJ)
	$(CXX) $(CXXFLAGS) -o flashpca $^ $(LDFLAGS)

# Eigen's own parallelisation is disabled in the static build, but the
# packed-genotype kernels still use OpenMP
flashpca_x86-64: LDFLAGS = $(BOOST) -Wl,--whole-archive -lpthread -Wl,--no-whole-archive
flashpca_x86-64: CXXFLAGS += -O3 -DNDEBUG -DVERSION=\"$(VERSION)\" \
   -funroll-loops -ftree-vectorize -ffast-math -fno-finite-math-only -static \
   -DEIGEN_DONT_PARALLELIZE
flashpca_x86-64: $(OBJ)
	$(CXX) $(CXXFLAGS) -o flashpca_x86-64 $^ $(LDFLAGS)

$(OBJ): %.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Tests of the products on packed genotypes, and of the flashpca program
# against reference results (see tests/run_tests.sh)
# (test_bedops_generic tests the portable kernels, which are otherwise only
# used on CPUs without AVX2 or NEON)
tests/test_bedops tests/test_bedops_generic: CXXFLAGS += -O3
tests/test_bedops_generic: CXXFLAGS += -DBEDOPS_GENERIC
tests/test_bedops tests/test_bedops_generic: tests/test_bedops.cpp bedops.cpp bedops.h
	$(CXX) $(CXXFLAGS) -I. -o $@ tests/test_bedops.cpp bedops.cpp $(OMPLIBS)

test: flashpca tests/test_bedops tests/test_bedops_generic
	tests/test_bedops
	tests/test_bedops_generic
	tests/run_tests.sh ./flashpca

clean:
	rm -f $(OBJ) flashpca flashpca_x86-64 tests/test_bedops \
	   tests/test_bedops_generic
