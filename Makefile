CXX ?= c++
CXXFLAGS ?= -std=c++20 -Wall -Wextra -Werror -O2 -Iinclude
SAN_CXXFLAGS ?= -std=c++20 -Wall -Wextra -Werror -g -O1 -fsanitize=address,undefined -fno-omit-frame-pointer -Iinclude

CORE_SRCS = src/collision.cpp src/world.cpp
BIN_SRCS = $(CORE_SRCS) src/main.cpp
TEST_SRCS = $(CORE_SRCS) tests/test_main.cpp

.PHONY: all test sanitize clean

all: build/physics_2d

build/physics_2d: $(BIN_SRCS) include/physics2d.hpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(BIN_SRCS) -o build/physics_2d

test: $(TEST_SRCS) include/physics2d.hpp
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(TEST_SRCS) -o build/test_physics
	./build/test_physics

sanitize: $(TEST_SRCS) include/physics2d.hpp
	@mkdir -p build
	$(CXX) $(SAN_CXXFLAGS) $(TEST_SRCS) -o build/test_physics_san
	./build/test_physics_san

clean:
	rm -rf build *.o *.dSYM *.ppm *.bmp
