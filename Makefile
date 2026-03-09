PROJECT_NAME := crest_cfd
MODE         ?= release

CXX      := g++
CXXFLAGS := -std=c++20 -Wall -Wextra -march=native -Wpedantic -fopenmp
CPPFLAGS := -Iinclude -Isrc
LDFLAGS  := -fopenmp

ifeq ($(MODE), release)
    CXXFLAGS += -O3 -DNDEBUG
else
    CXXFLAGS += -g -O0
endif

BUILD_DIR := build
RUNS_DIR  := runs
SRC_DIR   := src
INC_DIR   := include
BENCH_DIR := benchmarks
TEST_DIR  := tests

SRC      := $(SRC_DIR)/main.cpp
HEADERS  := $(shell find $(INC_DIR) $(SRC_DIR) -type f -name '*.hpp')
BIN      := $(BUILD_DIR)/$(PROJECT_NAME)

TEST_SRC := $(TEST_DIR)/tests.cpp
TEST_BIN := $(BUILD_DIR)/tests

CAVITY_FLOW_BIN      := $(BUILD_DIR)/cavity_flow
KELVIN_HELMHOLTZ_BIN := $(BUILD_DIR)/kelvin_helmholtz
TAYLOR_GREEN_BIN := $(BUILD_DIR)/taylor_green
ATMOSPHERIC_FLOW_BIN := $(BUILD_DIR)/atmospheric_flow
COUETTE_BIN := $(BUILD_DIR)/couette

.PHONY: all run clean test cavity_flow kelvin_helmholtz taylor_green atmospheric_flow couette

all: $(BIN)

run: $(BIN)
	./$(BIN)

test: $(TEST_BIN)
	./$(TEST_BIN)

clean:
	@rm -rf $(BUILD_DIR)
	@rm -rf $(RUNS_DIR)

cavity_flow: $(CAVITY_FLOW_BIN)
	@mkdir -p $(RUNS_DIR)/cavity_flow
	./$(CAVITY_FLOW_BIN)

kelvin_helmholtz: $(KELVIN_HELMHOLTZ_BIN)
	@mkdir -p $(RUNS_DIR)/kelvin_helmholtz
	./$(KELVIN_HELMHOLTZ_BIN)

taylor_green: $(TAYLOR_GREEN_BIN)
	@mkdir -p $(RUNS_DIR)/taylor_green
	./$(TAYLOR_GREEN_BIN)

atmospheric_flow: $(ATMOSPHERIC_FLOW_BIN)
	@mkdir -p $(RUNS_DIR)/atmospheric_flow
	./$(ATMOSPHERIC_FLOW_BIN)

couette: $(COUETTE_BIN)
	@mkdir -p $(RUNS_DIR)/couette
	./$(COUETTE_BIN)

$(BUILD_DIR)/%: $(BENCH_DIR)/%.cpp $(HEADERS)
	@mkdir -p $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< -o $@ $(LDFLAGS)

$(BIN): $(SRC) $(HEADERS)
	@mkdir -p $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< -o $@ $(LDFLAGS)

$(TEST_BIN): CPPFLAGS += -Itests
$(TEST_BIN): CXXFLAGS := $(filter-out -O3 -DNDEBUG, $(CXXFLAGS)) -g -O0
$(TEST_BIN): $(TEST_SRC) $(HEADERS)
	@mkdir -p $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $< -o $@ $(LDFLAGS)