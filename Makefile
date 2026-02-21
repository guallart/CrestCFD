MODE ?= debug

ifeq ($(OS),Windows_NT)
    MKDIR := if not exist bin mkdir bin
    RM    := if exist bin rmdir /s /q bin
    EXE   := .exe
    SEP   := \\
    MKDIR_STATIC := if not exist benchmarks\static_flow\bin mkdir benchmarks\static_flow\bin
else
    MKDIR := mkdir -p bin
    RM    := rm -rf bin
    EXE   :=
    SEP   := /
    MKDIR_STATIC := mkdir -p benchmarks/static_flow/bin
endif

CXX      := g++
CXXFLAGS := -std=c++20 -Wall -Wextra -march=native -Wpedantic -fopenmp
CPPFLAGS := -Iinclude -Isource

ifeq ($(MODE), release)
    CXXFLAGS += -O3 -ffast-math -DNDEBUG
else
    CXXFLAGS += -g -O0
endif

SRC      := source/main.cpp
HEADERS  := $(wildcard include/*.hpp source/*.hpp)
BIN      := bin/climate_flow_solver$(EXE)

TEST_SRC := tests/tests.cpp
TEST_BIN := bin/tests$(EXE)

STATIC_FLOW_SRC := benchmarks/static_flow/static_flow.cpp
STATIC_FLOW_BIN := benchmarks/static_flow/bin/static_flow$(EXE)

.PHONY: all run clean test static_flow

all: $(BIN)

run: $(BIN)
	.$(SEP)$(BIN)

test: $(TEST_BIN) $(HEADERS)
	.$(SEP)$(TEST_BIN)

clean:
	@$(RM)
	@$(RM) benchmarks/static_flow/bin

static_flow: $(STATIC_FLOW_SRC)
	@$(MKDIR_STATIC)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(STATIC_FLOW_SRC) -o $(STATIC_FLOW_BIN)
	.$(SEP)$(STATIC_FLOW_BIN)

$(BIN): $(SRC) $(HEADERS)
	@$(MKDIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< -o $@

$(TEST_BIN): $(TEST_SRC)
	@$(MKDIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $^ -o $@