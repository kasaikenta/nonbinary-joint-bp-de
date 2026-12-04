#ifndef TYPE_II_ONB_HPP
#define TYPE_II_ONB_HPP

#include <algorithm>
#include <stdexcept>
#include <vector>

inline bool supports_type_ii(int degree) {
  return degree == 1 || degree == 2 || degree == 3 ||
         degree == 5 || degree == 6 || degree == 9;
}

inline std::vector<int> type_ii_multiplication(int degree) {
  if (!supports_type_ii(degree)) {
    throw std::invalid_argument("supported type-II degrees: 1, 2, 3, 5, 6, 9");
  }
  const int q = 1 << degree;
  const int prime = 2 * degree + 1;
  // Coordinate i encodes beta_(i+1) in the draft's residue order.
  auto beta = [prime](int index) {
    index = (index + prime) % prime;
    index = std::min(index, prime - index);
    return index == 0 ? 0 : 1 << (index - 1);
  };
  std::vector<int> table(q * q, 0);
  for (int i = 1; i <= degree; ++i) {
    int* row = &table[(1 << (i - 1)) * q];
    // beta_i beta_j = beta_(i+j) + beta_(i-j).
    for (int j = 1; j <= degree; ++j) {
      row[1 << (j - 1)] = beta(i + j) ^ beta(i - j);
    }
    for (int y = 1; y < q; ++y) {
      int bit = y & -y;
      row[y] = row[bit] ^ row[y ^ bit];
    }
  }
  for (int x = 1; x < q; ++x) {
    int bit = x & -x;
    for (int y = 0; y < q; ++y) {
      table[x * q + y] = table[bit * q + y] ^ table[(x ^ bit) * q + y];
    }
  }
  return table;
}

#endif
