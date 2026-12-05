#####################################################
###                                               ###
### Makefile for luce                             ###
###                                               ###
### Duncan H. Forgan 01/02/2019          	  ###
###       				          ###
###                                               ###
#####################################################

# Compiler variables:
CC     = g++

VERSION = $(shell git describe --tags --abbrev=0)

# Git version
GIT_HASH = $(shell git describe --abbrev=9 --dirty --always)

# Define compiler flags
CFLAGS = -O3 -DVERSION=\"$(VERSION)\" -DGIT_HASH=\"${GIT_HASH}\" -std=c++11

# Create object files:
%.o: %.cpp
	$(CC) $(CFLAGS) -c $<
%.o: %.f90
	$(CC) $(CFLAGS) -c $<

# Source files (.F90)
SOURCESA = main.cpp Vector3D.cpp Body.cpp Star.cpp Planet.cpp PlanetSurface.cpp System.cpp parFile.cpp
OBJECTSA    = $(SOURCESA:.cpp=.o)

# Create executable files:
build: luce

luce:  $(OBJECTSA)
	$(CC) $(CFLAGS) -o $@ $(OBJECTSA)

lint:
	clang-tidy $(wildcard *.cpp) $(wildcard ../tests/*.cpp) -- -std=c++11 -I. -DVERSION=\"lint\" -DGIT_HASH=\"lint\"

test:
	@tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; \
	$(CC) $(CFLAGS) -I. ../tests/science.cpp Vector3D.cpp Body.cpp Star.cpp Planet.cpp PlanetSurface.cpp System.cpp parFile.cpp -o "$$tmp/science" && \
	$(CC) $(CFLAGS) -I. ../tests/orbits.cpp Vector3D.cpp Body.cpp Star.cpp Planet.cpp PlanetSurface.cpp System.cpp parFile.cpp -o "$$tmp/orbits" && \
	$(CC) $(CFLAGS) -I. ../tests/known_science.cpp Vector3D.cpp Body.cpp Star.cpp Planet.cpp PlanetSurface.cpp System.cpp parFile.cpp -o "$$tmp/known_science" && \
	$(CC) $(CFLAGS) $(SOURCESA) -o "$$tmp/luce" && \
	(cd "$$tmp" && ./science && ./orbits) && python3 ../tests/integration.py "$$tmp/luce" "$$tmp/known_science"

# Clean statements:
clean: 
	\rm *.o luce

# End Makefile
