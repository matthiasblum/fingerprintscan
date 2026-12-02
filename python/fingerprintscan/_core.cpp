// pybind11 module wrapping fpscan_core.hpp. 
// Results are returned as plain dicts/lists, and
// fingerprintscan/__init__.py turns them into dataclasses.

#include <pybind11/pybind11.h>  // must come before any standard header

#include "fpscan_core.hpp"

namespace py = pybind11;

namespace {

py::dict to_dict(const fpscan::MotifMatch &m) {
    py::dict d;
    d["number"] = m.number;
    d["id_score"] = m.id_score;
    d["profile_score"] = m.profile_score;
    d["pvalue"] = m.pvalue;
    d["sequence"] = m.sequence;
    d["length"] = m.length;
    d["position"] = m.position;
    d["low"] = m.low;
    d["high"] = m.high;
    return d;
}

py::dict to_dict(const fpscan::Hit &h) {
    py::list motifs;
    for (const fpscan::MotifMatch &m : h.motifs) motifs.append(to_dict(m));
    py::dict d;
    d["name"] = h.name;
    d["accession"] = h.accession;
    d["description"] = h.description;
    d["num_motifs"] = h.num_motifs;
    d["matched_motifs"] = h.matched_motifs;
    d["sum_id"] = h.sum_id;
    d["avg_id"] = h.avg_id;
    d["profile_score"] = h.profile_score;
    d["pvalue"] = h.pvalue;
    d["evalue"] = h.evalue;
    d["significant"] = h.significant;
    d["graphscan"] = h.graphscan;
    d["truncated"] = h.truncated;
    d["motifs"] = motifs;
    return d;
}

py::list to_list(const std::vector<fpscan::Hit> &hits) {
    py::list list;
    for (const fpscan::Hit &h : hits) list.append(to_dict(h));
    return list;
}

fpscan::ScanParams make_params(double evalue, int distance, double pvalue_threshold,
                               double num_sequences, double num_residues, bool method_pd) {
    fpscan::ScanParams params;
    params.evalue = evalue;
    params.distance = distance;
    params.pvalue_threshold = pvalue_threshold;
    params.num_sequences = num_sequences;
    params.num_residues = num_residues;
    params.method_pd = method_pd;
    params.validate();
    return params;
}

}  // namespace

PYBIND11_MODULE(_core, m) {
    m.doc() = "Low-level bindings for fingerPRINTScan. Use the fingerprintscan package instead.";

    py::register_exception_translator([](std::exception_ptr ptr) {
        try {
            if (ptr) std::rethrow_exception(ptr);
        } catch (const fpscan::FileError &e) {
            // OSError(errno, strerror, filename) yields e.g. FileNotFoundError.
            PyObject *exc = PyObject_CallFunction(PyExc_OSError, "iss", e.error_number, e.what(),
                                                  e.path.c_str());
            if (exc != nullptr) {
                PyErr_SetObject(reinterpret_cast<PyObject *>(Py_TYPE(exc)), exc);
                Py_DECREF(exc);
            }
        }
    });

    py::class_<fpscan::Database>(m, "Database")
        .def(py::init<const std::string &, int>(), py::arg("path"), py::arg("threshold"),
             py::call_guard<py::gil_scoped_release>())
        .def(
            "scan",
            [](const fpscan::Database &db, const std::string &sequence, double evalue, int distance,
               double pvalue_threshold, double num_sequences, double num_residues, bool method_pd) {
                fpscan::ScanParams params = make_params(evalue, distance, pvalue_threshold,
                                                        num_sequences, num_residues, method_pd);
                std::vector<fpscan::Hit> hits;
                {
                    py::gil_scoped_release release;
                    hits = db.scan(sequence, params);
                }
                return to_list(hits);
            },
            py::arg("sequence"), py::arg("evalue"), py::arg("distance"), py::arg("pvalue_threshold"),
            py::arg("num_sequences"), py::arg("num_residues"), py::arg("method_pd"))
        .def(
            "scan_fasta",
            [](const fpscan::Database &db, const std::string &path, double evalue, int distance,
               double pvalue_threshold, double num_sequences, double num_residues, bool method_pd) {
                fpscan::ScanParams params = make_params(evalue, distance, pvalue_threshold,
                                                        num_sequences, num_residues, method_pd);
                std::vector<std::pair<std::string, std::vector<fpscan::Hit>>> results;
                {
                    py::gil_scoped_release release;
                    results = db.scan_fasta(path, params);
                }
                py::list list;
                for (const auto &result : results)
                    list.append(py::make_tuple(result.first, to_list(result.second)));
                return list;
            },
            py::arg("path"), py::arg("evalue"), py::arg("distance"), py::arg("pvalue_threshold"),
            py::arg("num_sequences"), py::arg("num_residues"), py::arg("method_pd"));
}
