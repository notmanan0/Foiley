#include "core/json.hpp"

#include <charconv>

namespace foiley {

namespace {
struct Parser {
    std::string_view s;
    size_t i = 0;
    int depth = 0;

    [[noreturn]] void fail(const char* what) const {
        throw Error(fmt("JSON line %d: %s", int(1 + std::count(s.begin(), s.begin() + long(std::min(i, s.size())), '\n')), what));
    }
    char peek() {
        while (i < s.size() && (s[i] == ' ' || s[i] == '\n' || s[i] == '\r' || s[i] == '\t')) i++;
        return i < s.size() ? s[i] : '\0';
    }
    void expect(char c) {
        if (peek() != c) fail("unexpected character");
        i++;
    }
    std::string text() {
        expect('"');
        std::string out;
        auto hex = [&] {
            unsigned u = 0;
            if (i + 4 > s.size() || std::from_chars(&s[i], &s[i] + 4, u, 16).ptr != &s[i] + 4) fail("bad \\u escape");
            i += 4;
            return u;
        };
        for (;; i++) {
            if (i >= s.size()) fail("unterminated string");
            if (s[i] == '"') break;
            if (s[i] != '\\') {
                out += s[i];
                continue;
            }
            if (++i >= s.size()) fail("unterminated string");
            static constexpr std::string_view from = "\"\\/bfnrt", to = "\"\\/\b\f\n\r\t";
            if (auto k = from.find(s[i]); k != from.npos) {
                out += to[k];
                continue;
            }
            if (s[i++] != 'u') fail("bad escape");
            unsigned u = hex();
            if (u >= 0xD800 && u < 0xDC00 && s.substr(i, 2) == "\\u") {
                i += 2;
                u = 0x10000 + ((u - 0xD800) << 10) + (hex() - 0xDC00);
            }
            i--;
            if (u < 0x80) out += char(u);
            else {
                int extra = u < 0x800 ? 1 : u < 0x10000 ? 2 : 3;
                out += char((0xFF00 >> (extra + 1) & 0xFF) | (u >> 6 * extra));
                while (extra--) out += char(0x80 | (u >> 6 * extra & 0x3F));
            }
        }
        i++;
        return out;
    }
    Json value() {
        if (++depth > 200) fail("nested too deeply");
        Json r;
        char c = peek();
        if (c == '{' || c == '[') {
            char end = c == '{' ? '}' : ']';
            Json::Array a;
            Json::Object o;
            i++;
            if (peek() == end) i++;
            else
                for (;;) {
                    if (end == ']') a.push_back(value());
                    else {
                        std::string k = (peek(), text());
                        expect(':');
                        o.emplace_back(std::move(k), value());
                    }
                    if (peek() == end) {
                        i++;
                        break;
                    }
                    expect(',');
                }
            r = end == ']' ? Json(std::move(a)) : Json(std::move(o));
        } else if (c == '"') {
            r = text();
        } else if (s.substr(i, 4) == "true") {
            r = true, i += 4;
        } else if (s.substr(i, 5) == "false") {
            r = false, i += 5;
        } else if (s.substr(i, 4) == "null") {
            i += 4;
        } else {
            const size_t e = std::min(s.find_first_not_of("+-.0123456789eE", i), s.size());
            const std::string t(s.substr(i, e - i));
            char* end = nullptr;
            const double x = std::strtod(t.c_str(), &end);
            if (t.empty() || t[0] == '+' || *end) fail("expected a value");
            i = e;
            r = x;
        }
        depth--;
        return r;
    }
};

void quote(std::string& out, const std::string& s) {
    out += '"';
    for (char c : s) {
        if (c == '"' || c == '\\') out += '\\', out += c;
        else if (c == '\n') out += "\\n";
        else if (static_cast<unsigned char>(c) < 0x20) out += fmt("\\u%04x", c);
        else out += c;
    }
    out += '"';
}
}  // namespace

Json Json::parse(std::string_view text) {
    if (text.substr(0, 3) == "\xEF\xBB\xBF") text.remove_prefix(3);
    Parser p{text};
    Json r = p.value();
    if (p.peek() || p.i < text.size()) p.fail("text after the end");
    return r;
}

const Json& Json::operator[](std::string_view key) const {
    static const Json none;
    if (auto* o = std::get_if<Object>(&v))
        for (auto& [k, x] : *o)
            if (k == key) return x;
    return none;
}
Json& Json::set(const std::string& key, Json value) {
    if (is_null()) v = Object{};
    auto& o = std::get<Object>(v);
    for (auto& [k, x] : o)
        if (k == key) return x = std::move(value);
    return o.emplace_back(key, std::move(value)).second;
}
const Json::Array& Json::items() const {
    static const Array none;
    if (is_null()) return none;
    if (auto* a = std::get_if<Array>(&v)) return *a;
    throw Error("JSON: expected a list");
}
const Json::Object& Json::members() const {
    static const Object none;
    if (is_null()) return none;
    if (auto* o = std::get_if<Object>(&v)) return *o;
    throw Error("JSON: expected an object");
}
template <class T>
static const T* typed(const std::variant<std::nullptr_t, bool, double, std::string, Json::Array, Json::Object>& v, const char* what) {
    if (v.index() == 0) return nullptr;
    if (auto* p = std::get_if<T>(&v)) return p;
    throw Error(std::string("JSON: expected ") + what);
}
double Json::number(double otherwise) const {
    auto* p = typed<double>(v, "a number");
    return p ? *p : otherwise;
}
bool Json::boolean(bool otherwise) const {
    auto* p = typed<bool>(v, "true or false");
    return p ? *p : otherwise;
}
std::string Json::string(const std::string& otherwise) const {
    auto* p = typed<std::string>(v, "text");
    return p ? *p : otherwise;
}
Vec Json::numbers() const {
    Vec r;
    for (auto& x : items()) r.push_back(x.number(0));
    return r;
}
Vec3 Json::point(Vec3 d) const {
    if (is_null()) return d;
    if (is_object()) return {(*this)["x"].number(0), (*this)["y"].number(0), (*this)["z"].number(0)};
    Vec a = numbers();
    if (a.size() != 3) throw Error("JSON: a point needs three numbers");
    return {a[0], a[1], a[2]};
}

void Json::write(std::string& out, int indent, int depth) const {
    auto line = [&](int d) {
        if (indent >= 0) out += '\n', out.append(size_t(indent * d), ' ');
    };
    if (auto* b = std::get_if<bool>(&v)) out += *b ? "true" : "false";
    else if (auto* x = std::get_if<double>(&v)) {
        char buf[32];
        if (std::isfinite(*x)) out.append(buf, std::to_chars(buf, buf + 32, *x).ptr);
        else out += "null";
    } else if (auto* s = std::get_if<std::string>(&v)) quote(out, *s);
    else if (auto* a = std::get_if<Array>(&v)) {
        bool flat = std::none_of(a->begin(), a->end(), [](const Json& j) { return j.is_array() || j.is_object(); });
        out += '[';
        for (size_t i = 0; i < a->size(); i++) {
            if (i) out += flat && indent >= 0 ? ", " : ",";
            if (!flat) line(depth + 1);
            (*a)[i].write(out, indent, depth + 1);
        }
        if (!flat) line(depth);
        out += ']';
    } else if (auto* o = std::get_if<Object>(&v)) {
        out += '{';
        for (size_t i = 0; i < o->size(); i++) {
            if (i) out += ',';
            line(depth + 1);
            quote(out, (*o)[i].first), out += indent >= 0 ? ": " : ":";
            (*o)[i].second.write(out, indent, depth + 1);
        }
        if (!o->empty()) line(depth);
        out += '}';
    } else out += "null";
}
std::string Json::dump(int indent) const {
    std::string s;
    write(s, indent, 0);
    return s;
}

}  // namespace foiley
