// SPDX-License-Identifier: MIT-0
// Text formats and subprocess boundaries; no consensus policy belongs here.
#include "io.hpp"
#include <array>
#include <charconv>
#include <cctype>
#include <cerrno>
#include <fstream>
#include <spawn.h>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <sys/wait.h>

extern char **environ;

namespace hpc {
namespace {
void require(bool value, const std::string &message) {
  if (!value)
    throw std::runtime_error(message);
}
} // namespace
std::map<std::string, std::string> fasta(const std::string &path) {
  // Read plain FASTA only. Header descriptions are ignored, while duplicate IDs
  // are errors: silently replacing a template could select the wrong chromosome.
  std::map<std::string, std::string> out;
  if (path.empty())
    return out;
  std::ifstream in(path);
  require(bool(in), "Cannot open template " + path);
  std::string line, key;
  while (std::getline(in, line)) {
    if (line.empty())
      continue;
    if (line[0] == '>') {
      std::istringstream fields(line.substr(1));
      fields >> key;
      require(!key.empty() && !out.count(key), "Duplicate/empty template name");
      out[key] = {};
    } else {
      require(!key.empty(), "Sequence before FASTA header");
      for (unsigned char c : line)
        if (!std::isspace(c))
          out[key] += std::toupper(c);
    }
  }
  return out;
}
std::map<uint32_t, LayoutOffset> read_layout_offsets(const std::string &path) {
  std::map<uint32_t, LayoutOffset> result;
  if (path.empty())
    return result;
  std::ifstream in(path);
  require(bool(in), "Cannot open layout offset CSV " + path);
  std::string line;
  auto read_line = [&]() {
    if (!std::getline(in, line))
      return false;
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    return true;
  };
  require(read_line() && line == "tig_id,piece,template_offset_hpc,template_hpc_length",
          "Invalid layout offset CSV header in " + path);
  size_t line_number = 1;
  while (read_line()) {
    ++line_number;
    if (line.empty())
      continue;
    const std::string context = path + ":" + std::to_string(line_number);
    std::array<std::string_view, 4> fields;
    std::string_view row = line;
    for (size_t i = 0; i < fields.size(); ++i) {
      auto comma = row.find(',');
      require((comma == std::string_view::npos) == (i + 1 == fields.size()),
              "Expected four layout offset CSV fields at " + context);
      fields[i] = row.substr(0, comma);
      require(!fields[i].empty(), "Empty layout offset CSV field at " + context);
      if (comma != std::string_view::npos)
        row.remove_prefix(comma + 1);
    }
    auto parse = [&](auto &value, std::string_view field) {
      auto end = field.data() + field.size();
      auto converted = std::from_chars(field.data(), end, value);
      require(converted.ec == std::errc() && converted.ptr == end,
              "Invalid layout offset CSV coordinate at " + context);
    };
    uint32_t id;
    LayoutOffset offset;
    parse(id, fields[0]);
    parse(offset.offset, fields[2]);
    parse(offset.template_length, fields[3]);
    require(id > 0 && offset.offset >= -int64_t(UINT32_MAX) && offset.offset <= UINT32_MAX &&
                offset.template_length <= UINT32_MAX,
            "Out-of-range layout offset CSV coordinate at " + context);
    require(result.emplace(id, offset).second,
            "Duplicate tig ID in layout offset CSV at " + context);
  }
  require(in.eof() && !in.bad(), "Cannot read layout offset CSV " + path);
  return result;
}
void run(std::vector<std::string> args) {
  require(!args.empty(), "Cannot execute an empty command");
  // No shell interpolation: filenames and tier-derived strings remain arguments.
  std::vector<char *> ptr;
  for (auto &a : args)
    ptr.push_back(a.data());
  ptr.push_back(nullptr);
  // The caller can retain a chromosome-sized address space even after its
  // working buffers are freed. Avoid fork's page-table/commit overhead merely
  // to exec samtools. Spawn preserves PATH lookup, environment and literal argv.
  pid_t pid;
  const int error = posix_spawnp(&pid, ptr[0], nullptr, nullptr, ptr.data(), environ);
  if (error)
    throw std::system_error(error, std::generic_category(), "Cannot launch command: " + args[0]);
  int status = 0;
  pid_t waited;
  do {
    waited = waitpid(pid, &status, 0);
  } while (waited < 0 && errno == EINTR);
  if (waited < 0)
    throw std::system_error(errno, std::generic_category(), "Cannot wait for command: " + args[0]);
  if (WIFSIGNALED(status))
    throw std::runtime_error("Command killed by signal " + std::to_string(WTERMSIG(status)) + ": " +
                             args[0]);
  require(WIFEXITED(status) && WEXITSTATUS(status) == 0,
          "Command failed: " + args[0] +
              (WIFEXITED(status) ? " (exit status " + std::to_string(WEXITSTATUS(status)) + ")"
                                 : " (unexpected process status)"));
}
void write_fasta(std::ostream &f, const std::string &name, std::string_view s) {
  f << '>' << name << '\n';
  for (size_t p = 0; p < s.size(); p += 80)
    f.write(s.data() + p, std::min<size_t>(80, s.size() - p)) << '\n';
}
} // namespace hpc
