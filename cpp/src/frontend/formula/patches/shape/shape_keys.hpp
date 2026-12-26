// The keys by which the fragments of a piece are looked up (PatchShape).
#pragma once

#include <string>
#include <vector>

namespace bolt::detail {

    // By a piece and its signs against the planes that cross it, and by a piece and an entry piece.
    inline std::string key_of(int piece, const std::vector<char>& signs) {
        std::string s(reinterpret_cast<const char*>(&piece), sizeof(int));
        s.append(signs.begin(), signs.end());
        return s;
    }

    inline std::string entry_key(int piece, int entry) {
        std::string s(reinterpret_cast<const char*>(&piece), sizeof(int));
        s.append(reinterpret_cast<const char*>(&entry), sizeof(int));
        return s;
    }

}  // namespace bolt::detail
