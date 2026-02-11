ifeq ($(OS),Windows_NT)
    MKDIR := if not exist bin mkdir bin
    RM    := if exist bin rmdir /s /q bin
    EXE   := .exe
    SEP   := \\
else
    MKDIR := mkdir -p bin
    RM    := rm -rf bin
    EXE   :=
    SEP   := /
endif

CXX      := g++
CXXFLAGS := -std=c++20 -Wall -Wextra -march=native -pedantic # -O3 -ffast-math
CPPFLAGS := -Iinclude -Isource

SRC      := source/main.cpp
BIN      := bin/ClimateFlowSolver$(EXE)
TEST_SRC := tests/tests.cpp
TEST_BIN := bin/tests$(EXE)

all: $(BIN)

run: $(BIN)
	.$(SEP)$(BIN)

test: $(TEST_BIN)
	.$(SEP)$(TEST_BIN)

clean:
	@$(RM)

$(BIN): $(SRC)
	@$(MKDIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< -o $@

$(TEST_BIN): $(TEST_SRC) $(CORE_SRC)
	@$(MKDIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $^ -o $@

.PHONY: all run clean test