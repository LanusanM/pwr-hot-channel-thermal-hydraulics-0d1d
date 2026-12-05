# make        compile tous les .cpp de src/ en un exécutable : ./run
# make test   compile tests.cpp (à la racine) et lance les tests : ./tests
# make clean  supprime les fichiers compilés

CXX      = g++
CXXFLAGS = -std=c++17 -Wall -Wextra -O2 -Isrc

SRC = $(wildcard src/*.cpp)
OBJ = $(SRC:.cpp=.o)
HDR = $(wildcard src/*.hpp)
EXE = run

# Tout sauf main.o : le code de physique, partagé entre run et tests
CODE_OBJ = $(filter-out src/main.o, $(OBJ))

$(EXE): $(OBJ)
	$(CXX) $(OBJ) -o $(EXE)

src/%.o: src/%.cpp $(HDR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

tests: tests.cpp $(CODE_OBJ) $(HDR)
	$(CXX) $(CXXFLAGS) tests.cpp $(CODE_OBJ) -o tests

test: tests
	./tests

clean:
	rm -f src/*.o $(EXE) tests *.png *.csv

.PHONY: test clean
