# 호스트의 g++ 로 빌드한다: `make` 뒤 `./gsi-descriptors-calc data/2014/tempSDF.sdf out.tsv`.
CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Wpedantic
SRC      := main.cpp $(wildcard gsi/*.cpp)
OBJ      := $(SRC:.cpp=.o)

gsi-descriptors-calc: $(OBJ)
	$(CXX) $(CXXFLAGS) -o $@ $(OBJ)

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -I. -c -o $@ $<

clean:
	rm -f $(OBJ) gsi-descriptors-calc

.PHONY: clean
