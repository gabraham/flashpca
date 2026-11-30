
.PHONY: all

VERSION=2.1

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
else
	CXXFLAGS += -march=native -std=$(CXXSTD) -fopenmp
	BOOST = -L${BOOST_LIB} -lboost_program_options
endif


debug: LDFLAGS = $(BOOST)
debug: CXXFLAGS += -O0 -ggdb3 -DVERSION=\"$(VERSION)\"
debug: $(OBJ)
	$(CXX) $(CXXFLAGS) -o flashpca $^ $(LDFLAGS)

flashpca: LDFLAGS = $(BOOST)
flashpca: CXXFLAGS += -O3 -DNDEBUG -DVERSION=\"$(VERSION)\" \
   -funroll-loops -ftree-vectorize -ffast-math
flashpca: $(OBJ)
	$(CXX) $(CXXFLAGS) -o flashpca $^ $(LDFLAGS)

# Eigen's own parallelisation is disabled in the static build, but the
# packed-genotype kernels still use OpenMP
flashpca_x86-64: LDFLAGS = $(BOOST) -Wl,--whole-archive -lpthread -Wl,--no-whole-archive
flashpca_x86-64: CXXFLAGS += -O3 -DNDEBUG -DVERSION=\"$(VERSION)\" \
   -funroll-loops -ftree-vectorize -ffast-math -static \
   -DEIGEN_DONT_PARALLELIZE
flashpca_x86-64: $(OBJ)
	$(CXX) $(CXXFLAGS) -o flashpca_x86-64 $^ $(LDFLAGS)

$(OBJ): %.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

clean:
	rm -f $(OBJ) flashpca flashpca_x86-64
