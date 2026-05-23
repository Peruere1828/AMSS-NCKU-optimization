COMPILER ?= INTEL
CUDA_HOME = ${CUDA_PATH}

TP_CXX = mpiicpx
TP_FLAGS = -O3 -Wno-deprecated -Dnewc -qmkl=parallel -qopenmp


# AOCC 编译器配置
ifeq ($(COMPILER), AOCC)
    FFTWROOT = $(shell spack location -i amdfftw %aocc)
    AOCCROOT = $(shell spack location -i aocc)
    filein = -I$(CUDA_PATH)/include -I${FFTWROOT}/include
    LDLIBS = -L$(FFTWROOT)/lib -lfftw3 -lamdlibm -lflang -lflangrti -lstdc++ -lmpi -lpgmath -fopenmp
    LDLIBS += -Wl,-rpath,$(FFTWROOT)/lib -Wl,-rpath,${AOCCROOT}/lib
    CXXAPPFLAGS  = -O3 -Wno-deprecated -Dfortran3 -Dnewc -g -march=native -ffast-math
    f90appflags  = -O3 -cpp -g -march=native -ffast-math
    f90          = mpifort
    f77          = mpifort
    CXX          = mpicxx
    CC           = mpicxx
    CLINKER      = mpicxx
# Intel 编译器配置
else ifeq ($(COMPILER), INTEL)
    ## filein  = -I/usr/include -I/usr/lib/x86_64-linux-gnu/mpich/include -I/usr/lib/x86_64-linux-gnu/openmpi/lib/ -I/usr/lib/gcc/x86_64-linux-gnu/11/ -I/usr/include/c++/11/

    filein = -I$(CUDA_PATH)/include -I${MKLROOT}/include -I${MKLROOT}/include/fftw

    ## LDLIBS  = -L/usr/lib/x86_64-linux-gnu -lmpich -L/usr/lib64 -L/usr/lib/gcc/x86_64-linux-gnu/11 -lgfortran

    LDLIBS = -lifport -lifcore -lstdc++ -lmpi -L$(MKLROOT)/lib -lmkl_rt

    CXXAPPFLAGS  = -O3 -Wno-deprecated -march=native -mno-fma -Dfortran3 -Dnewc -DDEBUG_CHECK
    #f90appflags = -O3 -fpp
    # 可以开启-mprefer-vector-width=512
    f90appflags  = -O3 -fpp -g -march=native -DDEBUG_CHECK
    f90          = mpiifx
    f77          = mpiifx
    CXX          = mpiicpx
    CC           = mpiicpx
    CLINKER      = mpiicpx
else
    $(error Unknown compiler: $(COMPILER). Use GNU or INTEL)
endif

Cu = nvcc
CUDA_LIB_PATH = -L$(CUDA_HOME)/lib64 -lcudart
#CUDA_APP_FLAGS = -c -g -O3 --ptxas-options=-v -arch compute_13 -code compute_13,sm_13 -Dfortran3 -Dnewc
CUDA_APP_FLAGS = -c -g -O3 --ptxas-options=-v -Dfortran3 -Dnewc

