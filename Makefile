CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -pedantic
PYTHON ?= python3

brownian: src/brownian.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

.PHONY: figures
figures: brownian
	./brownian
	$(PYTHON) render.py
