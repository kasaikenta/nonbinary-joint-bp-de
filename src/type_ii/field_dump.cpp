#include "type_ii.hpp"
#include <iostream>
#include <string>
int main(int argc, char** argv) {
  if (argc != 2) return 2;
  int m = std::stoi(argv[1]);
  for (int value : type_ii_multiplication(m)) std::cout << value << '\n';
}
