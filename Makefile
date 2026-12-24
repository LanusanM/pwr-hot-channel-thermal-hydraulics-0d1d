# make        compile tous les .cpp de src/ en un exécutable : ./run
# make test   compile tests.cpp (à la racine) et lance les tests : ./tests
# make verif  compile verification.cpp et lance la vérification : ./verification
# make clean  supprime les fichiers compilés
# make -j8    compile plusieurs fichiers en parallèle

CXX      = g++
CXXFLAGS = -std=c++17 -Wall -Wextra -O2 -Isrc -MMD -MP

SRC = $(wildcard src/*.cpp)
OBJ = $(SRC:.cpp=.o)
EXE = run

CODE_OBJ = $(filter-out src/main.o, $(OBJ))

$(EXE): $(OBJ)
	$(CXX) $(OBJ) -o $(EXE)

src/%.o: src/%.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Tests
tests.o: tests.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

tests: tests.o $(CODE_OBJ)
	$(CXX) tests.o $(CODE_OBJ) -o tests

test: tests
	./tests

# Vérification
verification.o: verification.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

verification: verification.o $(CODE_OBJ)
	$(CXX) verification.o $(CODE_OBJ) -o verification

verif: verification
	./verification

clean:
	rm -f src/*.o src/*.d tests.o tests.d verification.o verification.d $(EXE) tests verification *.csv

.PHONY: test verif clean

-include $(OBJ:.o=.d) tests.d verification.d