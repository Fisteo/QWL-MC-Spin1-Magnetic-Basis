#metropolis.cc makefile

NAME = dis_config_generator

EXT = .cc

COMPILER = g++-7 -std=c++11 -fopenmp -O3 

BOOSTLIB = -I/usr/include/boost

all: build run

build:
	$(COMPILER) $(NAME)$(EXT) $(BOOSTLIB) -o $(NAME) -lgmp

test:
	$(COMPILER) -Wall $(NAME)$(EXT) $(BOOSTLIB) -o $(NAME) -lgmp

run:
	@./$(NAME)

clean:
	@clear
	rm -f $(NAME) *~
