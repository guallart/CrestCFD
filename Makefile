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
BIN      := bin/ClimateSolver$(EXE)

all: $(BIN)

$(BIN): $(SRC)
	@$(MKDIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< -o $@

run: $(BIN)
	.$(SEP)$(BIN)

clean:
	@$(RM)

.PHONY: all run clean