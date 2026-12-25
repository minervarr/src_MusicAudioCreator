#pragma once

#include <string_view>

namespace nava {

// Version of this library (not of the .nava file format).
[[nodiscard]] std::string_view version() noexcept;

// Version of the .nava text format this library reads. 0 = first draft.
[[nodiscard]] int format_version() noexcept;

}  // namespace nava
