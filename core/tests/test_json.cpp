/**
 * @file test_json.cpp
 * @brief Тесты JSON-парсера и сериализатора.
 */

#include "test_main.hpp"

#include <stdexcept>
#include <string>
#include <vector>

#include "xrd/json.hpp"

using xrd::Json;

TEST(json_default_value_is_null) {
    Json value;
    CHECK(value.isNull());
    CHECK(value.type() == Json::Type::Null);
    CHECK_EQ(value.dump(), "null");
    CHECK_EQ(value.size(), static_cast<std::size_t>(0));
}

TEST(json_boolean_roundtrip) {
    Json value = Json::boolean(true);
    CHECK(value.isBool());
    CHECK_EQ(value.asBool(), true);
    CHECK_EQ(value.dump(), "true");

    Json parsed = Json::parse("false");
    CHECK(parsed.isBool());
    CHECK_EQ(parsed.asBool(), false);
    CHECK_EQ(parsed.dump(), "false");
}

TEST(json_number_roundtrip) {
    Json value = Json::number(3.5);
    CHECK(value.isNumber());
    CHECK_NEAR(value.asNumber(), 3.5, 1e-12);
    CHECK_EQ(value.dump(), "3.5");

    Json parsed = Json::parse("3.5");
    CHECK(parsed.isNumber());
    CHECK_NEAR(parsed.asNumber(), 3.5, 1e-12);
}

TEST(json_integer_has_no_fraction_part) {
    Json value = Json::integer(42);
    CHECK(value.isNumber());
    CHECK_EQ(value.asInt(), 42);
    CHECK_NEAR(value.asNumber(), 42.0, 1e-12);
    CHECK_EQ(value.dump(), "42");
}

TEST(json_integral_double_dumps_without_fraction) {
    Json value = Json::number(42.0);
    CHECK_EQ(value.dump(), "42");
    CHECK_EQ(value.asInt(), 42);
}

TEST(json_number_uses_minimal_precision) {
    CHECK_EQ(Json::number(0.1).dump(), "0.1");
    CHECK_EQ(Json::number(2.5).dump(), "2.5");
    CHECK_EQ(Json::number(-7.0).dump(), "-7");

    const double original = 0.1;
    Json parsed = Json::parse(Json::number(original).dump());
    CHECK_NEAR(parsed.asNumber(), original, 1e-15);
}

TEST(json_string_roundtrip) {
    Json value = Json::string("привет");
    CHECK(value.isString());
    CHECK_EQ(value.asString(), "привет");

    Json parsed = Json::parse(value.dump());
    CHECK(parsed.isString());
    CHECK_EQ(parsed.asString(), "привет");
}

TEST(json_string_escapes_are_serialized) {
    Json value = Json::string("кавычка \" обратный слэш \\ перенос\n таб\t");
    const std::string dumped = value.dump();
    CHECK(dumped.find("\\\"") != std::string::npos);
    CHECK(dumped.find("\\\\") != std::string::npos);
    CHECK(dumped.find("\\n") != std::string::npos);
    CHECK(dumped.find("\\t") != std::string::npos);

    Json parsed = Json::parse(dumped);
    CHECK_EQ(parsed.asString(), value.asString());
}

TEST(json_parse_unicode_escape) {
    Json parsed = Json::parse("\"\\u00e9\"");
    CHECK(parsed.isString());
    CHECK_EQ(parsed.asString(), "\xc3\xa9");
}

TEST(json_parse_surrogate_pair) {
    Json parsed = Json::parse("\"\\ud83d\\ude00\"");
    CHECK(parsed.isString());
    CHECK_EQ(parsed.asString(), "\xf0\x9f\x98\x80");
}

TEST(json_array_basics) {
    Json array = Json::array();
    array.push(Json::integer(1));
    array.push(Json::string("два"));
    CHECK(array.isArray());
    CHECK_EQ(array.size(), static_cast<std::size_t>(2));
    CHECK_EQ(array.at(0).asInt(), 1);
    CHECK_EQ(array.at(1).asString(), "два");
    CHECK_EQ(array.items().size(), static_cast<std::size_t>(2));
}

TEST(json_at_out_of_range_returns_static_null) {
    const Json array = Json::array();
    const Json& missing = array.at(5);
    CHECK(missing.isNull());
    CHECK_EQ(missing.dump(), "null");
    CHECK_EQ(array.size(), static_cast<std::size_t>(0));
}

TEST(json_mutable_at_throws_out_of_range) {
    Json array = Json::array();
    bool thrown = false;
    try {
        array.at(0) = Json::integer(1);
    } catch (const std::out_of_range&) {
        thrown = true;
    }
    CHECK(thrown);
}

TEST(json_object_preserves_key_order) {
    Json object = Json::object();
    object.set("zebra", Json::integer(1));
    object.set("alpha", Json::integer(2));
    object.set("middle", Json::integer(3));

    const std::vector<std::string>& keys = object.keys();
    CHECK_EQ(keys.size(), static_cast<std::size_t>(3));
    CHECK_EQ(keys[0], "zebra");
    CHECK_EQ(keys[1], "alpha");
    CHECK_EQ(keys[2], "middle");
    CHECK_EQ(object.dump(), "{\"zebra\":1,\"alpha\":2,\"middle\":3}");
}

TEST(json_object_missing_key_returns_static_null) {
    const Json object = Json::object();
    CHECK(!object.has("нет"));
    const Json& missing = object["нет"];
    CHECK(missing.isNull());
}

TEST(json_object_set_replaces_value_without_reordering) {
    Json object = Json::object();
    object.set("first", Json::integer(1));
    object.set("second", Json::integer(2));
    object.set("first", Json::integer(3));

    CHECK_EQ(object.size(), static_cast<std::size_t>(2));
    CHECK_EQ(object["first"].asInt(), 3);
    CHECK_EQ(object.keys().size(), static_cast<std::size_t>(2));
    CHECK_EQ(object.keys()[0], "first");
    CHECK_EQ(object.keys()[1], "second");
}

TEST(json_index_operator_creates_missing_key) {
    Json object = Json::object();
    object["created"] = Json::integer(5);
    CHECK(object.has("created"));
    CHECK_EQ(object["created"].asInt(), 5);

    Json fresh;
    fresh["auto"] = Json::string("значение");
    CHECK(fresh.isObject());
    CHECK_EQ(fresh["auto"].asString(), "значение");
}

TEST(json_nested_structure_is_readable) {
    Json parsed = Json::parse("{\"a\":{\"b\":[1,2,{\"c\":\"d\"}]}}");
    CHECK(parsed.isObject());
    CHECK(parsed["a"].isObject());
    CHECK_EQ(parsed["a"]["b"].size(), static_cast<std::size_t>(3));
    CHECK_EQ(parsed["a"]["b"].at(2)["c"].asString(), "d");
}

TEST(json_parse_accepts_whitespace) {
    std::string error;
    Json parsed = Json::parse("  \n\t{ \"a\" : [ 1 , 2 ] , \"b\" : null }  \n", &error);
    CHECK(error.empty());
    CHECK(parsed.isObject());
    CHECK_EQ(parsed["a"].size(), static_cast<std::size_t>(2));
    CHECK(parsed["b"].isNull());
}

TEST(json_parse_rejects_trailing_garbage) {
    std::string error;
    Json parsed = Json::parse("{\"a\":1} мусор", &error);
    CHECK(parsed.isNull());
    CHECK(!error.empty());
    CHECK(error.find("Ошибка разбора JSON") != std::string::npos);
}

TEST(json_parse_empty_input_reports_error) {
    std::string error;
    Json parsed = Json::parse("", &error);
    CHECK(parsed.isNull());
    CHECK(!error.empty());
    CHECK(error.find("Ошибка разбора JSON") != std::string::npos);
}

TEST(json_parse_invalid_input_reports_error) {
    std::string error;
    Json parsed = Json::parse("{\"a\":}", &error);
    CHECK(parsed.isNull());
    CHECK(!error.empty());

    std::string error2;
    Json parsed2 = Json::parse("[1, 2", &error2);
    CHECK(parsed2.isNull());
    CHECK(!error2.empty());
}

TEST(json_parse_number_with_exponent) {
    std::string error;
    Json parsed = Json::parse("[1.5e3, 2e-3, 1E+2]", &error);
    CHECK(error.empty());
    CHECK_EQ(parsed.size(), static_cast<std::size_t>(3));
    CHECK_NEAR(parsed.at(0).asNumber(), 1500.0, 1e-9);
    CHECK_NEAR(parsed.at(1).asNumber(), 0.002, 1e-12);
    CHECK_NEAR(parsed.at(2).asNumber(), 100.0, 1e-9);
}

TEST(json_parse_integer_without_fraction) {
    Json parsed = Json::parse("123");
    CHECK(parsed.isNumber());
    CHECK_EQ(parsed.asInt(), 123);
    CHECK_EQ(parsed.dump(), "123");
}

TEST(json_dump_pretty_prints_with_indent) {
    Json object = Json::object();
    object.set("a", Json::integer(1));
    Json array = Json::array();
    array.push(Json::integer(2));
    object.set("b", array);

    const std::string pretty = object.dump(2);
    CHECK(pretty.find('\n') != std::string::npos);
    CHECK(pretty.find("  \"a\": 1") != std::string::npos);
    CHECK(pretty.find("  \"b\": [") != std::string::npos);
    CHECK_EQ(object.dump(0), object.dump());
}

TEST(json_roundtrip_of_all_types) {
    Json root = Json::object();
    root.set("null", Json::null());
    root.set("bool", Json::boolean(true));
    root.set("int", Json::integer(7));
    root.set("double", Json::number(2.5));
    root.set("string", Json::string("текст"));

    Json array = Json::array();
    array.push(Json::integer(1));
    array.push(Json::object());
    root.set("array", array);

    const std::string dumped = root.dump();
    Json parsed = Json::parse(dumped);
    CHECK(parsed.isObject());
    CHECK(parsed["null"].isNull());
    CHECK_EQ(parsed["bool"].asBool(), true);
    CHECK_EQ(parsed["int"].asInt(), 7);
    CHECK_NEAR(parsed["double"].asNumber(), 2.5, 1e-12);
    CHECK_EQ(parsed["string"].asString(), "текст");
    CHECK_EQ(parsed["array"].size(), static_cast<std::size_t>(2));
    CHECK_EQ(parsed.dump(), dumped);
}

TEST(json_type_mismatch_returns_defaults) {
    Json value = Json::string("не число");
    CHECK_NEAR(value.asNumber(-1.0), -1.0, 1e-12);
    CHECK_EQ(value.asInt(-5), -5);
    CHECK_EQ(value.asBool(true), true);
    CHECK_EQ(value.asString(), "не число");

    // Для значений не-строкового типа возвращается значение по умолчанию.
    const Json number = Json::integer(10);
    CHECK_EQ(number.asString("запасное"), "запасное");
    CHECK_NEAR(number.asNumber(-1.0), 10.0, 1e-12);
    CHECK_EQ(number.asInt(-5), 10);
    CHECK_EQ(number.asBool(true), true);  // возвращается значение по умолчанию
}

TEST(json_number_out_of_range_is_rejected) {
    std::string error;
    Json parsed = Json::parse("1e999", &error);
    CHECK(parsed.isNull());
    CHECK(!error.empty());
}

TEST(json_huge_double_keeps_scientific_form) {
    Json value = Json::number(1e300);
    CHECK_EQ(value.dump(), "1e+300");
    CHECK_EQ(value.asInt(-1), -1);
    CHECK_NEAR(value.asNumber(), 1e300, 1e285);
}

TEST(json_non_object_has_no_keys_or_items) {
    const Json number = Json::integer(5);
    const Json& missing = number["key"];
    CHECK(missing.isNull());
    CHECK(!number.has("key"));
    CHECK_EQ(number.keys().size(), static_cast<std::size_t>(0));
    CHECK_EQ(number.items().size(), static_cast<std::size_t>(0));
}
