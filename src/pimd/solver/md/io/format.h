// MD file schema, normalized run definition and valid output prefix.
#pragma once

#include "core/io/hdf5_io.h"
#include "solver/md/input.h"

namespace psiqmd::pimd::md_io {

std::string  encode_definition(const MdDefinition& definition);
MdDefinition decode_definition(const std::string& encoded);
void write_header(h5::File& file, const std::string& kind, const MdDefinition& definition, const std::string& encoded,
                  Step id);
MdDefinition read_header(const h5::File& file, const std::string& kind);
// Create the four attributes on a new file. Release the handles before closing the file.
class ProgressWriter {
   public:
    ProgressWriter(h5::File& file, const OutputProgress& initial);
    void publish(const OutputProgress& progress);

   private:
    h5::File&           file_;
    HighFive::Attribute last_sample_, last_frame_, frames_, samples_;
};

OutputProgress progress(const h5::File& file);

}  // namespace psiqmd::pimd::md_io
