#include "qpgen_utils.h"

#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <sys/stat.h>
#include <unistd.h>

htsFile* open_text_output(const std::string& path) {
    const bool gz = path.size() >= 3 && path.compare(path.size() - 3, 3, ".gz") == 0;
    htsFile* out = hts_open(path.c_str(), gz ? "wz" : "w");
    if (!out) error("Cannot open output file %s for writing", path.c_str());
    return out;
}

namespace {

// Temporaries of the open TextOutputs. A fixed array of C strings, so that the
// signal handler only reads pointers and calls unlink(). A released name is not
// freed: the handler may be reading it.
struct TempRegistry {
    static const int capacity = 256;
    char* volatile names[capacity];
    TempRegistry() { for (int i = 0; i < capacity; ++i) names[i] = nullptr; }
    void remove_all() {
        for (int i = 0; i < capacity; ++i) {
            const char* name = names[i];
            if (name) unlink(name);
        }
    }
};

void remove_temps_at_exit();
void remove_temps_on_signal(int sig);

TempRegistry& temp_registry() {
    // Constructed before atexit() is called, hence destroyed after the handler ran.
    static TempRegistry registry;
    static bool installed = false;
    if (!installed) {
        installed = true;
        std::atexit(remove_temps_at_exit);
        // A signal that was inherited as ignored (nohup, a background job of a
        // non-interactive shell) stays ignored.
        for (int sig : {SIGTERM, SIGINT, SIGHUP, SIGQUIT, SIGXCPU}) {
            struct sigaction old;
            if (sigaction(sig, nullptr, &old) != 0 || old.sa_handler == SIG_IGN) continue;
            struct sigaction action;
            std::memset(&action, 0, sizeof(action));
            action.sa_handler = remove_temps_on_signal;
            sigemptyset(&action.sa_mask);
            sigaction(sig, &action, nullptr);
        }
    }
    return registry;
}

void remove_temps_at_exit() { temp_registry().remove_all(); }

// Removes the temporaries and lets the signal end the process with its default
// action, so that the parent (a shell loop, a scheduler) sees death by the signal.
void remove_temps_on_signal(int sig) {
    temp_registry().remove_all();
    signal(sig, SIG_DFL);
    raise(sig); // delivered when the handler returns
}

} // namespace

void TextOutput::open(const std::string& path) {
    discard();
    path_ = path;
    tmp_ = path + ".tmp." + std::to_string((long)getpid());
    struct stat st;
    const bool exists = lstat(path.c_str(), &st) == 0;
    if (exists && S_ISDIR(st.st_mode)) error("Cannot open output file %s for writing", path.c_str());
    TempRegistry& registry = temp_registry();
    for (slot_ = 0; slot_ < TempRegistry::capacity && registry.names[slot_]; ++slot_) {}
    if (slot_ == TempRegistry::capacity) error("Too many output files are open (%d)", TempRegistry::capacity);
    const bool gz = path.size() >= 3 && path.compare(path.size() - 3, 3, ".gz") == 0;
    fp_ = hts_open(tmp_.c_str(), gz ? "wz" : "w");
    if (!fp_) {
        slot_ = -1;
        error("Cannot open output file %s for writing", path.c_str());
    }
    registry.names[slot_] = strdup(tmp_.c_str());
    // An earlier file under the final name would pass for the result of this run.
    if (exists) unlink(path.c_str());
}

void TextOutput::commit() {
    if (!fp_) error("Internal error: output file %s committed twice or never opened", path_.c_str());
    htsFile* fp = fp_;
    fp_ = nullptr;
    if (hts_close(fp) < 0) error("Failed to finish writing output file %s", path_.c_str());
    if (std::rename(tmp_.c_str(), path_.c_str()) != 0)
        error("Cannot rename %s to %s", tmp_.c_str(), path_.c_str());
    temp_registry().names[slot_] = nullptr;
    slot_ = -1;
}

void TextOutput::discard() {
    if (!fp_) return;
    hts_close(fp_);
    fp_ = nullptr;
    unlink(tmp_.c_str());
    temp_registry().names[slot_] = nullptr;
    slot_ = -1;
}

void TextOutput::restart() {
    if (!fp_) error("Internal error: output file %s restarted after it was closed", path_.c_str());
    const std::string path = path_;
    discard();
    open(path);
}

// identify overlapping IDS from list1 and list2, and store sorted overlapping IDs in overlapping_ids
int32_t identify_overlapping_ids(const std::vector<std::string>& list1, const std::vector<std::string>& list2, std::vector<std::string>& overlapping_ids) {
    std::map<std::string, std::pair<int32_t, int32_t> > id2cnt;
    for(size_t i = 0; i < list1.size(); ++i) {
        if ( ++id2cnt[list1[i]].first > 1 ) {
            error("Duplicate ID %s found in list1", list1[i].c_str());
        }
    }
    for(size_t i = 0; i < list2.size(); ++i) {
        if ( ++id2cnt[list2[i]].second > 1 ) {
            error("Duplicate ID %s found in list2", list2[i].c_str());
        }
    }
    overlapping_ids.clear();
    for(std::map<std::string, std::pair<int32_t, int32_t> >::iterator it = id2cnt.begin(); it != id2cnt.end(); ++it) {
        if ( it->second.first > 0 && it->second.second > 0 ) {
            overlapping_ids.push_back(it->first);
        }
    }
    return (int32_t)overlapping_ids.size();
}

// index overlapping IDs from list1 and list2, and store sorted indices in index1 and index2
int32_t index_overlapping_ids(const std::vector<std::string>& list1, const std::vector<std::string>& list2, std::vector<int32_t>& index1, std::vector<int32_t>& index2) {
    std::map<std::string, int32_t> id2idx1;
    std::map<std::string, int32_t> id2idx2;
    for(size_t i = 0; i < list1.size(); ++i) {
        if ( id2idx1.find(list1[i]) == id2idx1.end() ) {
            id2idx1[list1[i]] = i;
        }
        else {
            error("Duplicate ID %s found in list1", list1[i].c_str());
        }
    }
    for(size_t i = 0; i < list2.size(); ++i) {
        if ( id2idx2.find(list2[i]) == id2idx2.end() ) {
            id2idx2[list2[i]] = i;
        }
        else {
            error("Duplicate ID %s found in list2", list2[i].c_str());
        }
    }
    index1.clear();
    index2.clear();
    for(std::map<std::string, int32_t>::iterator it = id2idx1.begin(); it != id2idx1.end(); ++it) {
        if ( id2idx2.find(it->first) != id2idx2.end() ) {
            index1.push_back(it->second);
            index2.push_back(id2idx2[it->first]);
        }
    }
    return (int32_t) index1.size();
}

void fill_list_indices(const std::vector<std::string>& list, const std::map<std::string, int32_t>& list2idx, std::vector<int32_t>& indices)
{
    indices.clear();
    indices.resize(list.size(), -1);
    for (size_t i = 0; i < list.size(); ++i)
    {
        auto it = list2idx.find(list[i]);
        if (it == list2idx.end()) {
            error("Sample ID %s not found in the list provided", list[i].c_str());
        }
        indices[i] = it->second;
    }
}

int32_t rebuild_id2index_map(
    const std::vector<std::string>& ids,
    std::map<std::string, int32_t>& id2idx_map
)
{
    id2idx_map.clear();
    for (size_t i = 0; i < ids.size(); ++i)
    {
        const std::string& id = ids[i];
        if (id2idx_map.find(id) != id2idx_map.end()) {
            error("Duplicate ID %s found when rebuilding ID to index map", id.c_str());
        }
        id2idx_map[id] = i;
    }
    return (int32_t)id2idx_map.size();
}
