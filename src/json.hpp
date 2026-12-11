// 极简 JSON 解析/输出（仅满足本工具资料口径：对象、数组、字符串、数、布尔、null）。
#pragma once
#include <cctype>
#include <cmath>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace json {

struct Value;
using Array = std::vector<Value>;
using Object = std::map<std::string, Value>;

struct Value {
    using Data = std::variant<std::nullptr_t, bool, double, std::string, Array, Object>;
    Data data;
    Value() : data(nullptr) {}
    Value(std::nullptr_t) : data(nullptr) {}
    Value(bool b) : data(b) {}
    Value(double d) : data(d) {}
    Value(int i) : data(static_cast<double>(i)) {}
    Value(const char* s) : data(std::string(s)) {}
    Value(std::string s) : data(std::move(s)) {}
    Value(Array a) : data(std::move(a)) {}
    Value(Object o) : data(std::move(o)) {}

    bool is_null() const { return std::holds_alternative<std::nullptr_t>(data); }
    bool is_num() const { return std::holds_alternative<double>(data); }
    bool is_str() const { return std::holds_alternative<std::string>(data); }
    bool is_arr() const { return std::holds_alternative<Array>(data); }
    bool is_obj() const { return std::holds_alternative<Object>(data); }
    bool is_bool() const { return std::holds_alternative<bool>(data); }

    double num() const {
        if (!is_num()) throw std::runtime_error("JSON: 期望数值");
        return std::get<double>(data);
    }
    const std::string& str() const {
        if (!is_str()) throw std::runtime_error("JSON: 期望字符串");
        return std::get<std::string>(data);
    }
    bool boolean() const {
        if (!is_bool()) throw std::runtime_error("JSON: 期望布尔");
        return std::get<bool>(data);
    }
    const Array& arr() const {
        if (!is_arr()) throw std::runtime_error("JSON: 期望数组");
        return std::get<Array>(data);
    }
    const Object& obj() const {
        if (!is_obj()) throw std::runtime_error("JSON: 期望对象");
        return std::get<Object>(data);
    }
    const Value& at(const std::string& key) const {
        const auto& o = obj();
        auto it = o.find(key);
        if (it == o.end()) throw std::runtime_error("JSON: 缺少字段 " + key);
        return it->second;
    }
    const Value* find(const std::string& key) const {
        if (!is_obj()) return nullptr;
        const auto& o = obj();
        auto it = o.find(key);
        return it == o.end() ? nullptr : &it->second;
    }
    // 带默认值的读取
    double num_or(double dflt) const { return is_num() ? std::get<double>(data) : dflt; }
};

class Parser {
  public:
    explicit Parser(const std::string& text) : s_(text) {}
    Value parse() {
        Value v = parse_value();
        skip_ws();
        if (pos_ != s_.size()) throw std::runtime_error("JSON: 末尾存在多余内容");
        return v;
    }

  private:
    const std::string& s_;
    std::size_t pos_ = 0;

    void skip_ws() {
        while (pos_ < s_.size() && std::isspace(static_cast<unsigned char>(s_[pos_]))) ++pos_;
    }
    char peek() {
        skip_ws();
        if (pos_ >= s_.size()) throw std::runtime_error("JSON: 意外结束");
        return s_[pos_];
    }
    void expect(char c) {
        if (peek() != c) throw std::runtime_error(std::string("JSON: 期望字符 ") + c);
        ++pos_;
    }
    Value parse_value() {
        char c = peek();
        if (c == '{') return parse_object();
        if (c == '[') return parse_array();
        if (c == '"') return Value(parse_string());
        if (c == 't') { literal("true"); return Value(true); }
        if (c == 'f') { literal("false"); return Value(false); }
        if (c == 'n') { literal("null"); return Value(nullptr); }
        return parse_number();
    }
    void literal(const char* word) {
        for (const char* p = word; *p; ++p) {
            if (pos_ >= s_.size() || s_[pos_] != *p) throw std::runtime_error("JSON: 字面量错误");
            ++pos_;
        }
    }
    Value parse_object() {
        expect('{');
        Object o;
        if (peek() == '}') { ++pos_; return Value(std::move(o)); }
        while (true) {
            if (peek() != '"') throw std::runtime_error("JSON: 对象键须为字符串");
            std::string key = parse_string();
            expect(':');
            o.emplace(std::move(key), parse_value());
            char c = peek();
            if (c == ',') { ++pos_; continue; }
            if (c == '}') { ++pos_; break; }
            throw std::runtime_error("JSON: 对象分隔符错误");
        }
        return Value(std::move(o));
    }
    Value parse_array() {
        expect('[');
        Array a;
        if (peek() == ']') { ++pos_; return Value(std::move(a)); }
        while (true) {
            a.push_back(parse_value());
            char c = peek();
            if (c == ',') { ++pos_; continue; }
            if (c == ']') { ++pos_; break; }
            throw std::runtime_error("JSON: 数组分隔符错误");
        }
        return Value(std::move(a));
    }
    std::string parse_string() {
        expect('"');
        std::string out;
        while (true) {
            if (pos_ >= s_.size()) throw std::runtime_error("JSON: 字符串未闭合");
            char c = s_[pos_++];
            if (c == '"') break;
            if (c == '\\') {
                if (pos_ >= s_.size()) throw std::runtime_error("JSON: 转义不完整");
                char e = s_[pos_++];
                switch (e) {
                    case '"': out += '"'; break;
                    case '\\': out += '\\'; break;
                    case '/': out += '/'; break;
                    case 'b': out += '\b'; break;
                    case 'f': out += '\f'; break;
                    case 'n': out += '\n'; break;
                    case 'r': out += '\r'; break;
                    case 't': out += '\t'; break;
                    case 'u': {
                        if (pos_ + 4 > s_.size()) throw std::runtime_error("JSON: \\u 转义不完整");
                        unsigned code = 0;
                        for (int i = 0; i < 4; ++i) {
                            char h = s_[pos_++];
                            code <<= 4;
                            if (h >= '0' && h <= '9') code |= h - '0';
                            else if (h >= 'a' && h <= 'f') code |= h - 'a' + 10;
                            else if (h >= 'A' && h <= 'F') code |= h - 'A' + 10;
                            else throw std::runtime_error("JSON: \\u 转义非法");
                        }
                        // 仅处理 BMP 非代理对；足够本资料使用
                        if (code < 0x80) out += static_cast<char>(code);
                        else if (code < 0x800) {
                            out += static_cast<char>(0xC0 | (code >> 6));
                            out += static_cast<char>(0x80 | (code & 0x3F));
                        } else {
                            out += static_cast<char>(0xE0 | (code >> 12));
                            out += static_cast<char>(0x80 | ((code >> 6) & 0x3F));
                            out += static_cast<char>(0x80 | (code & 0x3F));
                        }
                        break;
                    }
                    default: throw std::runtime_error("JSON: 未知转义");
                }
            } else {
                out += c;
            }
        }
        return out;
    }
    Value parse_number() {
        skip_ws();
        std::size_t start = pos_;
        if (pos_ < s_.size() && (s_[pos_] == '-' || s_[pos_] == '+')) ++pos_;
        bool any = false;
        while (pos_ < s_.size() &&
               (std::isdigit(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '.' ||
                s_[pos_] == 'e' || s_[pos_] == 'E' || s_[pos_] == '+' || s_[pos_] == '-')) {
            ++pos_;
            any = true;
        }
        if (!any) throw std::runtime_error("JSON: 数值非法");
        double v = 0;
        if (std::sscanf(s_.substr(start, pos_ - start).c_str(), "%lf", &v) != 1)
            throw std::runtime_error("JSON: 数值解析失败");
        if (!std::isfinite(v)) throw std::runtime_error("JSON: 数值须为有限值");
        return Value(v);
    }
};

inline Value parse(const std::string& text) { return Parser(text).parse(); }

// 输出：紧凑 JSON，数值保留足够精度。
inline void write_escaped(std::string& out, const std::string& s) {
    out += '"';
    for (char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (static_cast<unsigned char>(c) < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof buf, "\\u%04x", c);
                    out += buf;
                } else {
                    out += c;
                }
        }
    }
    out += '"';
}

inline void write_value(std::string& out, const Value& v, int indent, int depth);

inline void write_indent(std::string& out, int indent, int depth) {
    if (indent <= 0) return;
    out += '\n';
    out.append(static_cast<std::size_t>(indent * depth), ' ');
}

inline void write_value(std::string& out, const Value& v, int indent, int depth) {
    if (v.is_null()) { out += "null"; return; }
    if (v.is_bool()) { out += v.boolean() ? "true" : "false"; return; }
    if (v.is_num()) {
        char buf[32];
        std::snprintf(buf, sizeof buf, "%.10g", v.num());
        out += buf;
        return;
    }
    if (v.is_str()) { write_escaped(out, v.str()); return; }
    if (v.is_arr()) {
        out += '[';
        bool first = true;
        for (const auto& e : v.arr()) {
            if (!first) out += ',';
            write_indent(out, indent, depth + 1);
            write_value(out, e, indent, depth + 1);
            first = false;
        }
        write_indent(out, indent, depth);
        out += ']';
        return;
    }
    out += '{';
    bool first = true;
    for (const auto& [k, e] : v.obj()) {
        if (!first) out += ',';
        write_indent(out, indent, depth + 1);
        write_escaped(out, k);
        out += ':';
        if (indent > 0) out += ' ';
        write_value(out, e, indent, depth + 1);
        first = false;
    }
    write_indent(out, indent, depth);
    out += '}';
}

inline std::string dump(const Value& v, int indent = 0) {
    std::string out;
    write_value(out, v, indent, 0);
    return out;
}

}  // namespace json
