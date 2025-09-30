#metropolis.cc makefile

NAME = config_generator_weight_testing

EXT = .cc

COMPILER = g++ -std=c++11 -fopenmp -O3 

BOOSTLIB = -I/usr/include/boost

all: build run clean

build:
	$(COMPILER) $(NAME)$(EXT) $(BOOSTLIB) -o $(NAME) -lgmp

test:
	$(COMPILER) -Wall $(NAME)$(EXT) $(BOOSTLIB) -o $(NAME) -lgmp

run:
	@./$(NAME)

clean:
	@clear
	rm -f $(NAME) *~
