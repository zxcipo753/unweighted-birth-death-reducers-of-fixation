#pragma once

#include <charconv>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string_view>
#include <vector>

namespace census {
[[noreturn]] inline void fail(const char *what, const char *detail) {
  std::fprintf(stderr, "%s: %s\n", what, detail);
  std::exit(EXIT_FAILURE);
}

inline std::uint64_t number(std::string_view text, std::uint64_t lo,
                            std::uint64_t hi, const char *name) {
  std::uint64_t value;
  const char *end = text.data() + text.size();
  auto result = std::from_chars(text.data(), end, value);
  if (result.ec != std::errc{} || result.ptr != end || value < lo || value > hi)
    fail(name, "invalid or out-of-range integer");
  return value;
}

inline int workers(const char *text) {
  return static_cast<int>(number(text, 1, 128, "workers (1..128)"));
}

inline std::vector<std::uint64_t> graphs(int n) {
  char path[48];
  std::snprintf(path, sizeof(path), "census/g%d.bin", n);
  auto *file = std::fopen(path, "rb");
  if (!file)
    fail(path, "cannot open graph table");
  if (std::fseek(file, 0, SEEK_END) != 0)
    fail(path, "cannot seek to end of graph table");
  const long bytes = std::ftell(file);
  constexpr auto width = sizeof(std::uint64_t);
  if (bytes <= 0 || bytes % width || bytes / width > std::numeric_limits<int>::max())
    fail(path, "invalid graph table length");
  if (std::fseek(file, 0, SEEK_SET) != 0)
    fail(path, "cannot rewind graph table");
  std::vector<std::uint64_t> data(bytes / width);
  if (std::fread(data.data(), width, data.size(), file) != data.size())
    fail(path, "incomplete graph table read");
  if (std::fclose(file) != 0)
    fail(path, "cannot close graph table");
  return data;
}
} // namespace census
