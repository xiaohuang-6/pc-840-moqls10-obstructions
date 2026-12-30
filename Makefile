PYTHON ?= python3
CXX ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Werror

.PHONY: all cpp run verify clean

all: cpp run verify

cpp: cpp/pc840_crosscheck

cpp/pc840_crosscheck: cpp/pc840_crosscheck.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

run: cpp/pc840_crosscheck
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) scripts/run_all.py

verify: cpp/pc840_crosscheck
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) scripts/verify_all.py

clean:
	rm -f cpp/pc840_crosscheck
	rm -rf scripts/__pycache__
