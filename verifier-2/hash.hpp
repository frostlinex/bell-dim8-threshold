#pragma once
#include <cstdint>
#include <cstddef>
struct Mix{ size_t operator()(uint64_t x) const { x^=x>>30; x*=0xbf58476d1ce4e5b9ull; x^=x>>27; x*=0x94d049bb133111ebull; return x^(x>>31);} };
