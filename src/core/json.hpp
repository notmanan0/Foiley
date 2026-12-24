// A small JSON value: ordered objects, a strict parser, and output that round-trips doubles.
#pragma once
#include "core/core.hpp"
#include <map>
#include <variant>

namespace foiley {

class Json {
public:
    using Array = std::vector<Json>;
    using Object = std::vector<std::pair<std::string, Json>>;
    Json() = default;
    Json(std::nullptr_t) {}
    Json(bool b) : v(b) {}
    Json(double x) : v(x) {}
    Json(int x) : v(double(x)) {}
    Json(size_t x) : v(double(x)) {}
    Json(const char* s) : v(std::string(s)) {}
    Json(std::string s) : v(std::move(s)) {}
    Json(Array a) : v(std::move(a)) {}
    Json(Object o) : v(std::move(o)) {}
    Json(const Vec& a) : v(Array(a.begin(), a.end())) {}
    Json(Vec3 p) : v(Array{p.x, p.y, p.z}) {}

    static Json parse(std::string_view text);
    std::string dump(int indent = -1) const;

    bool is_null() const { return v.index() == 0; }
    bool is_array() const { return std::holds_alternative<Array>(v); }
    bool is_object() const { return std::holds_alternative<Object>(v); }
    /// Member of an object, or null.
    const Json& operator[](std::string_view key) const;
    const Json& operator[](const char* key) const { return (*this)[std::string_view(key)]; }
    /// Member to assign; it is added when missing.
    Json& set(const std::string& key, Json value);
    const Array& items() const;
    const Object& members() const;

    // with a default for null; a value of another type is an error
    double number(double otherwise) const;
    int integer(int otherwise) const { return int(std::lround(number(otherwise))); }
    bool boolean(bool otherwise) const;
    std::string string(const std::string& otherwise = {}) const;
    Vec numbers() const;
    /// [x, y, z] or {"x":, "y":, "z":}.
    Vec3 point(Vec3 otherwise = {}) const;

private:
    std::variant<std::nullptr_t, bool, double, std::string, Array, Object> v;
    void write(std::string& out, int indent, int depth) const;
};

}  // namespace foiley
