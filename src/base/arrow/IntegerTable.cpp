#include "oos/base/arrow/IntegerTable.hpp"

#include <memory>
#include <utility>

namespace oos::base
{

namespace
{

// What both structures of the table point into; each holds a reference and drops it when released.
struct Contents
{
    std::string name;
    std::vector<std::int32_t> values;
    ArrowSchema columnSchema{};
    ArrowArray columnArray{};
    ArrowSchema* schemaChild = nullptr;
    ArrowArray* arrayChild = nullptr;
    const void* columnBuffers[2] = {nullptr, nullptr};
    const void* tableBuffers[1] = {nullptr};
};
using SharedContents = std::shared_ptr<Contents>;

template <typename Structure>
void release(Structure* structure)
{
    delete static_cast<SharedContents*>(structure->private_data);
    structure->private_data = nullptr;
    structure->release = nullptr;
}

} // namespace

ImportedTable integerTable(std::string columnName, std::vector<std::int32_t> values)
{
    const auto contents = std::make_shared<Contents>();
    contents->name = std::move(columnName);
    contents->values = std::move(values);
    const auto length = static_cast<std::int64_t>(contents->values.size());

    // The column: its release is that of the table (the Arrow interface: a consumer releases the parent only).
    contents->columnSchema.format = "i";
    contents->columnSchema.name = contents->name.c_str();
    contents->columnBuffers[1] = contents->values.data();
    contents->columnArray.length = length;
    contents->columnArray.n_buffers = 2;
    contents->columnArray.buffers = contents->columnBuffers;
    contents->schemaChild = &contents->columnSchema;
    contents->arrayChild = &contents->columnArray;

    ArrowSchema schema{};
    schema.format = "+s";
    schema.name = "";
    schema.n_children = 1;
    schema.children = &contents->schemaChild;
    schema.release = &release<ArrowSchema>;
    ArrowArray array{};
    array.length = length;
    array.n_buffers = 1;
    array.buffers = contents->tableBuffers;
    array.n_children = 1;
    array.children = &contents->arrayChild;
    array.release = &release<ArrowArray>;
    schema.private_data = new SharedContents(contents);
    array.private_data = new SharedContents(contents);
    return {schema, array};
}

} // namespace oos::base
