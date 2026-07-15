CXX ?= c++
CXXFLAGS ?= -O3 -DNDEBUG -std=c++17 -Wall -Wextra -Wpedantic -pthread

.PHONY: all clean

all: cpm_distance

cpm_distance: cpm_distance.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -f cpm_distance

test: cpm_distance
	python3 test_bruteforce.py
