MODE ?= release

MKDIR := mkdir -p bin

CXX      := g++
CXXFLAGS := -std=c++20 -Wall -Wextra -march=native -Wpedantic -fopenmp
CPPFLAGS := -Iinclude -Isource
LDFLAGS  := -fopenmp

ifeq ($(MODE), release)
	CXXFLAGS += -O3 -DNDEBUG
else
	CXXFLAGS += -g -O0
endif

SRC      := source/main.cpp
HEADERS  := $(wildcard include/*.hpp source/*.hpp)
BIN      := bin/climate_flow_solver

TEST_SRC := tests/tests.cpp
TEST_BIN := bin/tests

STATIC_FLOW_SRC := benchmarks/static_flow/static_flow.cpp
STATIC_FLOW_BIN := benchmarks/static_flow/bin/static_flow

COLLIDING_JETS_SRC := benchmarks/colliding_jets/colliding_jets.cpp
COLLIDING_JETS_BIN := benchmarks/colliding_jets/bin/colliding_jets

CAVITY_FLOW_SRC := benchmarks/cavity_flow/cavity_flow.cpp
CAVITY_FLOW_BIN := benchmarks/cavity_flow/bin/cavity_flow

KELVIN_HELMHOLTZ_SRC := benchmarks/kelvin_helmholtz/kelvin_helmholtz.cpp
KELVIN_HELMHOLTZ_BIN := benchmarks/kelvin_helmholtz/bin/kelvin_helmholtz

.PHONY: all run clean test static_flow colliding_jets cavity_flow kelvin_helmholtz

all: $(BIN)

run: $(BIN)
	./$(BIN)

test: $(TEST_BIN)
	./$(TEST_BIN)

clean:
	@rm -rf bin/*
	@rm -rf outputs/*
	@rm -rf benchmarks/static_flow/outputs/*
	@rm -rf benchmarks/static_flow/bin/*
	@rm -rf benchmarks/colliding_jets/bin/*
	@rm -rf benchmarks/colliding_jets/outputs/*
	@rm -rf benchmarks/cavity_flow/bin/*
	@rm -rf benchmarks/cavity_flow/outputs/*
	@rm -rf benchmarks/kelvin_helmholtz/bin/*
	@rm -rf benchmarks/kelvin_helmholtz/outputs/*

static_flow: $(STATIC_FLOW_SRC) $(HEADERS)
	@mkdir -p benchmarks/static_flow/bin
	@mkdir -p benchmarks/static_flow/outputs
	@rm -rf benchmarks/static_flow/outputs/*
	@rm -rf benchmarks/static_flow/bin/*
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(STATIC_FLOW_SRC) -o $(STATIC_FLOW_BIN) $(LDFLAGS)
	./$(STATIC_FLOW_BIN)

colliding_jets: $(COLLIDING_JETS_SRC) $(HEADERS)
	@mkdir -p benchmarks/colliding_jets/bin
	@mkdir -p benchmarks/colliding_jets/outputs
	@rm -rf benchmarks/colliding_jets/bin/*
	@rm -rf benchmarks/colliding_jets/outputs/*
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(COLLIDING_JETS_SRC) -o $(COLLIDING_JETS_BIN) $(LDFLAGS)
	./$(COLLIDING_JETS_BIN)

cavity_flow: $(CAVITY_FLOW_SRC) $(HEADERS)
	@mkdir -p benchmarks/cavity_flow/bin
	@mkdir -p benchmarks/cavity_flow/outputs
	@rm -rf benchmarks/cavity_flow/bin/*
	@rm -rf benchmarks/cavity_flow/outputs/*
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(CAVITY_FLOW_SRC) -o $(CAVITY_FLOW_BIN) $(LDFLAGS)
	./$(CAVITY_FLOW_BIN)

kelvin_helmholtz: $(KELVIN_HELMHOLTZ_SRC) $(HEADERS)
	@mkdir -p benchmarks/kelvin_helmholtz/bin
	@mkdir -p benchmarks/kelvin_helmholtz/outputs
	@rm -rf benchmarks/kelvin_helmholtz/bin/*
	@rm -rf benchmarks/kelvin_helmholtz/outputs/*
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(KELVIN_HELMHOLTZ_SRC) -o $(KELVIN_HELMHOLTZ_BIN) $(LDFLAGS)
	./$(KELVIN_HELMHOLTZ_BIN)

$(BIN): $(SRC) $(HEADERS)
	@$(MKDIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< -o $@ $(LDFLAGS)

$(TEST_BIN): CXXFLAGS := $(filter-out -O3 -DNDEBUG, $(CXXFLAGS)) -g -O0

$(TEST_BIN): $(TEST_SRC) $(HEADERS)
	@$(MKDIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< -o $@ $(LDFLAGS)