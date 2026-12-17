#ifndef QPGEN_METHOD_STATUS_H
#define QPGEN_METHOD_STATUS_H

#include <limits>
#include <string>

// Outcome of one unit of work of region-assoc-twotraits (a method, or one trait or
// direction of it), as written to the status file.
//   OK      : the unit ran and its files have their rows
//   SKIPPED : the data do not allow the method (no usable variant, collinear
//             traits, ...); its files are header-only
//   FAILED  : the method ran into a numerical or resource failure
enum class UnitState { OK, SKIPPED, FAILED };

struct UnitStatus {
    std::string method, unit;
    UnitState state = UnitState::OK;
    std::string reason = ".";  // short code, '.' if none
    std::string message = "."; // one line for the log and the status file
    int niter = -1, converged = -1, n_cs = -1; // -1 = not applicable
    double seconds = std::numeric_limits<double>::quiet_NaN();

    void set(UnitState s, const std::string& code, const std::string& text) {
        state = s;
        reason = code;
        message = text;
    }
};

inline const char* unit_state_name(UnitState s) {
    return s == UnitState::OK ? "ok" : s == UnitState::SKIPPED ? "skipped" : "failed";
}

#endif
