#include <vector>
#include <iostream>

template <typename T>
std::vector<T> linspace(T start, T end, size_t num) {
    std::vector<T> result;
    
    if (num == 0) return result;
    if (num == 1) {
        result.push_back(start);
        return result;
    }

    result.reserve(num);
    T step = (end - start) / static_cast<T>(num - 1);

    for (size_t i = 0; i < num; ++i) {
        result.push_back(start + static_cast<T>(i) * step);
    }

    return result;
}