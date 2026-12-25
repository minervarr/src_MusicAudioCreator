#pragma once
#include <expected>
#include <string>
#include <string_view>

#include "nava/document.hh"

namespace nava {

struct ParseError {
    int line = 0;    // 1-based
    int column = 0;  // 1-based
    std::string message;
};

std::expected<Document, ParseError> parse(std::string_view text);

}  // namespace nava
