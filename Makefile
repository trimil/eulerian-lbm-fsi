# =============================================================================
#  Makefile — LBM D2Q9-TRT
# =============================================================================

# NB : `?=` ne s'applique jamais à CXX (make le prédéfinit à `c++`).
# macOS : Apple clang ne supporte pas -fopenmp → GCC Homebrew (libgomp incluse).
# Surchargeable : `make CXX=g++-14`.
ifeq ($(shell uname -s),Darwin)
CXX      = g++-15
else
CXX      = g++
endif
# -march=native : active AVX2/AVX-512 selon le CPU (SIMD 4 à 8 doubles au lieu de
#   2 en SSE2 par défaut) → élargit les boucles `#pragma omp simd` (AB2/RK2 update,
#   sigma) et les stencils auto-vectorisés (MUSCL, Kpoly). -funroll-loops aide les
#   boucles courtes à corps fixe. /!\ binaire non portable vers un CPU plus ancien.
# ARCH peut être surchargé : `make ARCH=-march=x86-64-v3` pour un binaire portable.
ARCH     ?= -march=native -funroll-loops
# -fno-math-errno : sqrt/log sans mise à jour d'errno → sqrt inliné (vsqrtsd)
#   au lieu d'un appel libm ; résultats IEEE inchangés (pas de -ffast-math).
CXXFLAGS ?= -std=c++17 -O3 $(ARCH) -fno-math-errno -fopenmp -Wall -Wextra -Wno-unused-parameter
INCLUDES = -Iinclude

# Sources (NB : les obstacles sont header-only)
SRCS = \
    src/globals.cpp \
    src/init.cpp \
    src/boundary.cpp \
    src/profiler.cpp \
    src/main.cpp \
    src/output.cpp \
    src/muscl.cpp \
    src/solid_mask.cpp \
    src/lagrangian.cpp \
    src/conservation.cpp \
    src/mm_diagnostics.cpp
OBJS = $(SRCS:.cpp=.o)
TARGET = lbm

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) $(OBJS) -o $@

%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

clean:
	rm -f $(OBJS) $(TARGET)

# Toutes les .o dépendent de tous les .hpp (simplification)
$(OBJS): $(wildcard include/*.hpp include/*.h)
