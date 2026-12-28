# Help message
help:
	@echo "Available targets:" 
	@echo "  make			 - Build the TandemTwist binary"
	@echo "  make clean		 - Remove generated files"
	@echo "  make test		 - Genotype the example regions in test/"

# abPOA headers are in src/include/abpoa/ (the bioconda package of abpoa only has the library: conda install -c bioconda abpoa)
ABPOA_INC := src/include/abpoa

# macOS (Apple Silicon and Intel) uses Apple's own compiler (xcode-select --install), Linux uses g++
UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S), Darwin)
CXX := /usr/bin/clang++
# the conda headers are system headers here: Apple clang has other warnings than g++, they should not stop the build
PLATFORM_FLAGS := -O3 -g -Wall -Wextra -Wno-unknown-pragmas
INCLUDE_FLAG := -isystem
# conda sets these for its own compiler, with Apple clang they mix two C++ libraries
unexport CPATH LIBRARY_PATH SDKROOT CPLUS_INCLUDE_PATH
else
CXX := g++
PLATFORM_FLAGS := -funroll-loops -ftree-vectorize -fopenmp -Wall -Wextra -Werror -O3 -g -mtune=native -Wno-unknown-pragmas
INCLUDE_FLAG := -I
endif

# Check if CONDA_PREFIX is set
.DEFAULT_GOAL := default
ifndef CONDA_PREFIX
	HTSLIB_CHECK := $(shell if [ -e "/usr/local/lib/libhts.so" ] || [ -e "/usr/local/lib/libhts.dylib" ]; then echo 1; else echo 0; fi)
ifeq ($(HTSLIB_CHECK), 1)
	# Use system htslib
CXXFLAGS=-std=c++20 $(PLATFORM_FLAGS) $(INCLUDE_FLAG) /usr/local/include -I$(ABPOA_INC)
LDFLAGS=-lhts -labpoa -larmadillo -lz -lpthread -lm -Wl,-rpath,/usr/local/lib -L/usr/local/lib
else
	$(error CONDA_PREFIX not set and htslib library not found in system)
endif
else
# Check if htslib library exists in the Conda environment
HTSLIB_CHECK := $(shell if [ -e "$(CONDA_PREFIX)/lib/libhts.so" ] || [ -e "$(CONDA_PREFIX)/lib/libhts.dylib" ]; then echo 1; else echo 0; fi)
ifeq ($(HTSLIB_CHECK), 0)
	$(error htslib library not found in CONDA_PREFIX)
endif
# Check if abpoa library exists in the Conda environment
ABPOA_LIB := $(CONDA_PREFIX)/lib/libabpoa.a
ABPOA_CHECK := $(shell if [ -e "$(ABPOA_LIB)" ]; then echo 1; else echo 0; fi)
ifeq ($(ABPOA_CHECK), 0)
$(error abpoa library not found in CONDA_PREFIX, install it with: conda install -c bioconda abpoa)
endif
# Use Conda htslib and abpoa
CXXFLAGS=-std=c++23 $(PLATFORM_FLAGS) $(INCLUDE_FLAG) $(CONDA_PREFIX)/include -I$(ABPOA_INC)
LDFLAGS=-lhts -lfmt -larmadillo -Wl,-rpath,$(CONDA_PREFIX)/lib -L$(CONDA_PREFIX)/lib $(ABPOA_LIB) -lz -lpthread -lm
endif

.PHONY: default clean install

# Source files
SRCS := src/assemblyInput.cpp src/LongReadInput.cpp src/parseCommandLine.cpp src/ConsensusAligner.cpp src/ReadHaplotyper.cpp src/MotifAlignerCounter.cpp src/helper.cpp src/TandemTwisterConstructor.cpp src/creatVcfOutput.cpp src/AbpoaWrapper.cpp src/LocalPhasing.cpp src/HomopolymerModel.cpp src/StutterModel.cpp src/Methylation.cpp src/MoleculeTable.cpp src/SomaticModel.cpp src/main.cpp 

# Object files
OBJS := $(SRCS:.cpp=.o)
# dependency files written by -MMD, they are included at the end so a change in a header rebuilds every object file that uses it
DEPS := $(OBJS:.o=.d)


# Default target
default: tandemtwister

# Rule to compile each source file into an object file
%.o: %.cpp
	$(CXX) $(CXXFLAGS) -MMD -MP -c $< -o $@



tandemtwister: $(OBJS)
	$(CXX) $(CXXFLAGS) -o tandemtwister $(OBJS) $(LDFLAGS)

clean:
	rm -f tandemtwister $(OBJS) $(DEPS)

install: tandemtwister
	@echo "Installing tandemtwister binary to /usr/local/bin"
	@sudo install -m 755 tandemtwister /usr/local/bin

.PHONY: test

test : tandemtwister
	@echo "Genotyping the example regions"
	@./tandemtwister germline -b test/example.bam -r test/ref_test.fa -m test/example_tr_regions.bed -o test/test_sample -sn test -rt CCS -s 0
	@test "$$(gzip -dc test/test_sample.vcf.gz | grep -vc '^#')" -eq "$$(grep -c . test/example_tr_regions.bed)" || { echo "Test failed: regions are missing in test/test_sample.vcf.gz"; exit 1; }
	@copies="$$(gzip -dc test/test_sample.vcf.gz | grep -v '^#' | head -3 | cut -f10 | cut -d: -f2 | xargs)"; test "$$copies" = "4,4 2,2 4,4" || { echo "Test failed: the first three regions have the copy numbers $$copies, not 4,4 2,2 4,4"; exit 1; }
	@echo "Test passed, the result is in test/test_sample.vcf.gz"

-include $(DEPS)
