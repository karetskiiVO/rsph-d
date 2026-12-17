module rsph_core.traits.utils;

import std.traits : Unqual, lvalueOf, rvalueOf;

enum hasGetter(ObjectType, string name, DataType) =
    is(Unqual!(typeof(__traits(getMember, lvalueOf!(const ObjectType), name))) == DataType);

enum hasSetter(ObjectType, string name, DataType) =
    __traits(compiles, __traits(getMember, lvalueOf!ObjectType, name) = rvalueOf!DataType);

enum hasSetterAndGetter(ObjectType, string name, DataType) =
    hasGetter!(ObjectType, name, DataType) &&
    hasSetter!(ObjectType, name, DataType);
