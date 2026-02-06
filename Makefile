CXX      := g++
CXXFLAGS := -std=c++11 -O2 -Wall
LDFLAGS  :=

UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
  LAPACK_LIBS ?= -framework Accelerate
else
  LAPACK_LIBS ?= -llapack -lblas
endif
KS_LDLIBS := $(LAPACK_LIBS)

BIN_DIR := bin
TF_DIR  := src/tf
KS_DIR  := src/ks

TF_COMMON_SOURCES := $(TF_DIR)/funzioni.cpp $(TF_DIR)/parametri.cpp
TF_COMMON_OBJECTS := $(TF_COMMON_SOURCES:.cpp=.o)
TF_HEADERS        := $(TF_DIR)/funzioni.hpp $(TF_DIR)/parametri.hpp
TF_PROGRAMS       := TF TF_sweep_sigma TF_sweep_E
TF_BINS           := $(addprefix $(BIN_DIR)/,$(TF_PROGRAMS))

KS_COMMON_SOURCES := $(KS_DIR)/funzioni_ks.cpp $(KS_DIR)/parametri.cpp
KS_COMMON_OBJECTS := $(KS_COMMON_SOURCES:.cpp=.o)
KS_HEADERS        := $(KS_DIR)/funzioni_ks.hpp $(KS_DIR)/parametri.hpp
KS_PROGRAMS       := KS KS_sweep_sigma KS_sweep_E KS_sweep_deltaL
KS_BINS           := $(addprefix $(BIN_DIR)/,$(KS_PROGRAMS))

.PHONY: all tf ks clean cleanall help \
        run_TF run_TF_sweep_sigma run_TF_sweep_E \
        run_KS run_KS_sweep_sigma run_KS_sweep_E run_KS_sweep_deltaL

all: $(BIN_DIR) tf ks
tf: $(TF_BINS)
ks: $(KS_BINS)

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(TF_DIR)/%.o: $(TF_DIR)/%.cpp $(TF_HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@
	@echo "✓ Compilato: $@"

$(KS_DIR)/%.o: $(KS_DIR)/%.cpp $(KS_HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@
	@echo "✓ Compilato: $@"

$(BIN_DIR)/TF: $(TF_DIR)/TF.cpp $(TF_COMMON_OBJECTS) $(TF_HEADERS) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $(TF_DIR)/TF.cpp $(TF_COMMON_OBJECTS) $(LDFLAGS)
	@echo "✓ Compilato: $@"

$(BIN_DIR)/TF_sweep_sigma: $(TF_DIR)/TF_sweep_sigma.cpp $(TF_COMMON_OBJECTS) $(TF_HEADERS) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $(TF_DIR)/TF_sweep_sigma.cpp $(TF_COMMON_OBJECTS) $(LDFLAGS)
	@echo "✓ Compilato: $@"

$(BIN_DIR)/TF_sweep_E: $(TF_DIR)/TF_sweep_E.cpp $(TF_COMMON_OBJECTS) $(TF_HEADERS) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $(TF_DIR)/TF_sweep_E.cpp $(TF_COMMON_OBJECTS) $(LDFLAGS)
	@echo "✓ Compilato: $@"

$(BIN_DIR)/KS: $(KS_DIR)/KS.cpp $(KS_COMMON_OBJECTS) $(KS_HEADERS) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $(KS_DIR)/KS.cpp $(KS_COMMON_OBJECTS) $(LDFLAGS) $(KS_LDLIBS)
	@echo "✓ Compilato: $@"

$(BIN_DIR)/KS_sweep_sigma: $(KS_DIR)/KS_sweep_sigma.cpp $(KS_COMMON_OBJECTS) $(KS_HEADERS) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $(KS_DIR)/KS_sweep_sigma.cpp $(KS_COMMON_OBJECTS) $(LDFLAGS) $(KS_LDLIBS)
	@echo "✓ Compilato: $@"

$(BIN_DIR)/KS_sweep_E: $(KS_DIR)/KS_sweep_E.cpp $(KS_COMMON_OBJECTS) $(KS_HEADERS) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $(KS_DIR)/KS_sweep_E.cpp $(KS_COMMON_OBJECTS) $(LDFLAGS) $(KS_LDLIBS)
	@echo "✓ Compilato: $@"

$(BIN_DIR)/KS_sweep_deltaL: $(KS_DIR)/KS_sweep_deltaL.cpp $(KS_COMMON_OBJECTS) $(KS_HEADERS) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $(KS_DIR)/KS_sweep_deltaL.cpp $(KS_COMMON_OBJECTS) $(LDFLAGS) $(KS_LDLIBS)
	@echo "✓ Compilato: $@"

run_TF: $(BIN_DIR)/TF
	./$(BIN_DIR)/TF

run_TF_sweep_sigma: $(BIN_DIR)/TF_sweep_sigma
	./$(BIN_DIR)/TF_sweep_sigma

run_TF_sweep_E: $(BIN_DIR)/TF_sweep_E
	./$(BIN_DIR)/TF_sweep_E

run_KS: $(BIN_DIR)/KS
	./$(BIN_DIR)/KS

run_KS_sweep_sigma: $(BIN_DIR)/KS_sweep_sigma
	./$(BIN_DIR)/KS_sweep_sigma

run_KS_sweep_E: $(BIN_DIR)/KS_sweep_E
	./$(BIN_DIR)/KS_sweep_E

run_KS_sweep_deltaL: $(BIN_DIR)/KS_sweep_deltaL
	./$(BIN_DIR)/KS_sweep_deltaL

clean:
	rm -f $(TF_BINS) $(KS_BINS) $(TF_COMMON_OBJECTS) $(KS_COMMON_OBJECTS)
	@echo "✓ File puliti"

cleanall: clean
	rm -f output.txt sweep_sigma_results.txt E_break_vs_sigma.txt
	@echo "✓ Tutti i file puliti"

help:
	@echo "Targets:"
	@echo "  make / make all         - build TF + KS into ./bin"
	@echo "  make tf                 - build TF only"
	@echo "  make ks                 - build KS only"
	@echo "  make clean              - remove binaries and objects"
	@echo "  make cleanall           - clean + remove output txt"
	@echo ""
	@echo "Run:"
	@echo "  make run_TF"
	@echo "  make run_TF_sweep_sigma"
	@echo "  make run_TF_sweep_E"
	@echo "  make run_KS"
	@echo "  make run_KS_sweep_sigma"
	@echo "  make run_KS_sweep_E"
	@echo "  make run_KS_sweep_deltaL"