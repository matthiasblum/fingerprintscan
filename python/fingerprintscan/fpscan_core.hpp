// Core of the fingerPRINTScan Python bindings.
//
// The original sources in src/ are compiled unmodified into the translation
// unit that includes this header:
//
//  * PrintsDbase and FingerPrint are only defined in FingerPrint.cc (next to
//    main()), so the .cc files themselves are #included here. main() is
//    renamed with a macro so it does not clash with the host program.
//  * printf() is routed to std::cout through a macro, so that all output of
//    the original code goes through a single stream that can be silenced.
//  * PrintsDbase::ParseCompact() always parses the database *and* scans the
//    FASTA file given to the PrintsDbase constructor, printing tables to
//    stdout. The database is therefore loaded once against /dev/null , 
//    and the per-sequence loop of PrintsDbase::FindFingerPrintMatches() 
//    is reimplemented below with the public classes of the original code, 
//    returning structured results instead of printed tables 
//    and freeing everything it allocates.
//
// The original code relies on global variables, so all calls into it are
// serialised with a process-wide mutex.

#ifndef FPSCAN_CORE_HPP
#define FPSCAN_CORE_HPP

// Every standard header used by src/ is included before the macros below, so
// that the macros only apply to the original sources.
#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <math.h>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <stdio.h>
#include <string>
#include <time.h>
#include <utility>
#include <vector>

int fpscan_printf(const char *format, ...);

#define printf fpscan_printf
#define main fingerprintscan_main

#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#pragma GCC diagnostic ignored "-Wreorder"
#pragma GCC diagnostic ignored "-Wsign-compare"
#pragma GCC diagnostic ignored "-Wunused-but-set-variable"
#pragma GCC diagnostic ignored "-Wunused-variable"
#pragma GCC diagnostic ignored "-Wwrite-strings"
#if !defined(__clang__)
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif
#endif

#include "mystring.cc"
#include "Score.cc"
#include "Sequence_database.cc"
#include "PathFinder.cc"
#include "SubstitutionMatrix.cc"
#include "FrequencyTable.cc"
#include "FingerPrint.cc"

#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

#undef main
#undef printf

int fpscan_printf(const char *format, ...) {
    va_list args;
    va_start(args, format);
    va_list args_copy;
    va_copy(args_copy, args);
    char small[1024];
    int n = std::vsnprintf(small, sizeof small, format, args);
    if (n >= 0 && static_cast<size_t>(n) < sizeof small) {
        std::cout.write(small, n);
    } else if (n > 0) {
        std::vector<char> large(static_cast<size_t>(n) + 1);
        std::vsnprintf(large.data(), large.size(), format, args_copy);
        std::cout.write(large.data(), n);
    }
    va_end(args_copy);
    va_end(args);
    return n;
}

namespace fpscan {

// Access to the private PrintsDbase::FingerPrintHead without modifying the
// original sources: explicit template instantiations may name private members.
namespace detail {
template <typename Tag, typename Tag::type Member>
struct Accessor {
    friend typename Tag::type get(Tag) { return Member; }
};
struct FingerPrintHeadTag {
    typedef FingerPrint *PrintsDbase::*type;
    friend type get(FingerPrintHeadTag);
};
template struct Accessor<FingerPrintHeadTag, &PrintsDbase::FingerPrintHead>;

inline FingerPrint *&fingerprint_head(PrintsDbase &db) {
    return db.*get(FingerPrintHeadTag());
}

inline std::mutex &global_mutex() {
    static std::mutex mutex;
    return mutex;
}

// Discards everything written to it.
class NullBuffer : public std::streambuf {
protected:
    int overflow(int c) override { return traits_type::not_eof(c); }
    std::streamsize xsputn(const char *, std::streamsize n) override { return n; }
};

// Temporarily redirects a stream to another buffer, restoring the original
// buffer and formatting state on destruction.
class StreamRedirect {
public:
    StreamRedirect(std::ostream &stream, std::streambuf *buffer)
        : stream_(stream), format_(nullptr) {
        format_.copyfmt(stream);
        previous_ = stream.rdbuf(buffer);
    }
    ~StreamRedirect() {
        stream_.rdbuf(previous_);
        stream_.copyfmt(format_);
        stream_.clear();
    }
    StreamRedirect(const StreamRedirect &) = delete;
    StreamRedirect &operator=(const StreamRedirect &) = delete;

private:
    std::ostream &stream_;
    std::ios format_;
    std::streambuf *previous_;
};

// Some names and descriptions in PRINTS have trailing spaces, which the
// fixed-width CLI output hides.
inline std::string strip(const char *s) {
    std::string str(s);
    const char *space = " \t\r\n";
    std::size_t first = str.find_first_not_of(space);
    if (first == std::string::npos) return {};
    return str.substr(first, str.find_last_not_of(space) - first + 1);
}
}  // namespace detail

// Raised when a file cannot be opened (mapped to OSError in Python).
class FileError : public std::runtime_error {
public:
    FileError(int error_number, const std::string &path)
        : std::runtime_error(std::strerror(error_number)), error_number(error_number), path(path) {}
    int error_number;
    std::string path;
};

// Scan parameters: the defaults are those of the fingerPRINTScan command line.
struct ScanParams {
    double evalue = 0.1;               // -e  E-value threshold
    int distance = 10;                 // -d  allowed inter-motif distance deviation (%), 0 = off
    double pvalue_threshold = 0.1;     // -x  motif p-value threshold (-x n => 10^-n)
    double num_sequences = 80000.0;    // -E  number of sequences in the primary database
    double num_residues = 29610260.0;  // -E  number of residues in the primary database
    bool method_pd = false;            // -M  E = p.D instead of E = p.(N/n)

    void validate() const {
        if (!(evalue > 0)) throw std::invalid_argument("evalue must be greater than 0");
        if (distance < 0 || distance > 100)
            throw std::invalid_argument("distance must be between 0 and 100");
        if (!(pvalue_threshold > 0))
            throw std::invalid_argument("pvalue_threshold must be greater than 0");
        if (!(num_sequences > 0)) throw std::invalid_argument("num_sequences must be greater than 0");
        if (!(num_residues > 0)) throw std::invalid_argument("num_residues must be greater than 0");
    }
};

// One motif of a fingerprint matched on the sequence (a "3TB" line).
struct MotifMatch {
    int number;         // motif number within the fingerprint (1-based)
    float id_score;     // IdScore
    int profile_score;  // PfScore
    double pvalue;      // Pvalue
    std::string sequence;
    int length;         // Len
    int position;       // pos (1-based start in the sequence)
    int low;            // low  (lowest start of the motif in the training set)
    int high;           // high (highest start of the motif in the training set)
};

// A fingerprint matched on the sequence (a "2TB" line).
struct Hit {
    std::string name;
    std::string accession;
    std::string description;
    int num_motifs;      // motifs in the fingerprint
    int matched_motifs;  // motifs in the best path
    float sum_id;        // SumId
    float avg_id;        // AveId
    int profile_score;   // ProfScore
    double pvalue;       // Ppvalue (product of the motif p-values)
    double evalue;       // Evalue
    bool significant;    // evalue below the E-value threshold (1TBH / 2TBH / 3TBH lines)
    std::string graphscan;
    bool truncated;      // path search exceeded the maximum allowed complexity
    std::vector<MotifMatch> motifs;
};

class Database {
public:
    // Loads a compact (.pval) PRINTS database. `threshold` is the profile
    // score threshold (-t), which is applied when the database is loaded.
    explicit Database(const std::string &path, int threshold = 15) {
        if (threshold < 1) throw std::invalid_argument("threshold must be at least 1");
        check_database(path);

        std::lock_guard<std::mutex> lock(detail::global_mutex());
        detail::NullBuffer null_buffer;
        detail::StreamRedirect silence_out(std::cout, &null_buffer);
        detail::StreamRedirect silence_err(std::cerr, &null_buffer);

        ::threshold = threshold;  // read by Motif::ConstructFT while parsing
        ::CONSENSUS = 0;
        ::GRAPH = 0;
        ::GRAPHDEBUG = 0;
        matrix_.reset(new SubstitutionMatrix(62));
        dbase_.reset(new PrintsDbase(path.c_str(), mystring("/dev/null"), matrix_.get()));
        // Parses the database, then scans the (empty) /dev/null FASTA file.
        dbase_->ParseCompact(0, 1, 0.1f);
    }

    ~Database() {
        std::lock_guard<std::mutex> lock(detail::global_mutex());
        FingerPrint *&head = detail::fingerprint_head(*dbase_);
        while (head != 0) {
            FingerPrint *next = head->next;
            delete head;
            head = next;
        }
    }

    Database(const Database &) = delete;
    Database &operator=(const Database &) = delete;

    // Scans one protein sequence. Whitespace and '*' are removed as when
    // reading a FASTA file. Residues are not upper-cased (as in the CLI).
    std::vector<Hit> scan(const std::string &sequence, const ScanParams &params) const {
        params.validate();
        std::string residues;
        residues.reserve(sequence.size());
        for (char c : sequence) {
            if (!std::isspace(static_cast<unsigned char>(c)) && c != '*') residues += c;
        }
        std::lock_guard<std::mutex> lock(detail::global_mutex());
        Sequence seq(mystring("Fasta sequence"), mystring(""), mystring(residues.c_str()));
        return scan_sequence(seq, params);
    }

    // Scans all sequences of a FASTA file, parsed exactly like the CLI does.
    // Returns (sequence name, hits) pairs, in file order.
    std::vector<std::pair<std::string, std::vector<Hit>>> scan_fasta(const std::string &path,
                                                                     const ScanParams &params) const {
        params.validate();
        check_readable(path);

        std::lock_guard<std::mutex> lock(detail::global_mutex());
        std::vector<std::unique_ptr<Sequence>> sequences;
        {
            SequenceDatabase reader;  // its destructor does not free the sequences
            detail::NullBuffer null_buffer;
            detail::StreamRedirect silence_err(std::cerr, &null_buffer);
            int ok = reader.ReadFasta(mystring(path.c_str()));
            for (Sequence *s = reader.head; s != 0;) {
                Sequence *next = s->next;
                s->next = 0;
                sequences.emplace_back(s);
                s = next;
            }
            reader.head = 0;
            if (!ok) throw FileError(EIO, path);
        }

        std::vector<std::pair<std::string, std::vector<Hit>>> results;
        results.reserve(sequences.size());
        for (std::unique_ptr<Sequence> &seq : sequences) {
            results.emplace_back(std::string(seq->name.peek()), scan_sequence(*seq, params));
            seq.reset();
        }
        return results;
    }

private:
    static void check_readable(const std::string &path) {
        std::FILE *file = std::fopen(path.c_str(), "r");
        if (file == 0) throw FileError(errno, path);
        std::fclose(file);
    }

    static void check_database(const std::string &path) {
        check_readable(path);
        std::ifstream in(path.c_str());
        std::string first_line;
        if (!std::getline(in, first_line) || first_line.empty() || first_line[0] != '#')
            throw std::invalid_argument("not a compact (.pval) PRINTS database: " + path);
    }

    // Same steps as the body of PrintsDbase::FindFingerPrintMatches() for one
    // sequence. The caller must hold the global mutex.
    std::vector<Hit> scan_sequence(Sequence &seq, const ScanParams &params) const {
        ::CONSENSUS = 0;
        ::GRAPH = 0;
        ::GRAPHDEBUG = 0;

        for (FingerPrint *fp = detail::fingerprint_head(*dbase_); fp != 0; fp = fp->next) {
            seq.fppoint = seq.scorelist.AddFp(fp->fpname, fp->num_of_motifs, fp->accession, fp->fpinfo);
            fp->ScoreSequence(seq.Getresidue_list(), seq.fppoint);
        }
        seq.scorelist.CleanUp();

        // The CLI stores the E-value threshold (-e) in a float.
        const double evalue_threshold = double(float(params.evalue));
        DatabaseValues dbv;
        PathFinderList pathfinders(evalue_threshold);
        pathfinders.setDBVs(&dbv, params.num_residues, params.num_sequences, params.method_pd);

        std::set<PathFinder *> truncated;
        for (FpScore *fps = seq.scorelist.Schead; fps != 0; fps = fps->next) {
            std::stringbuf messages;
            PathFinder *pf;
            {
                detail::StreamRedirect capture(std::cerr, &messages);
                pf = pathfinders.CreatePathFinder(fps, params.pvalue_threshold,
                                                  float(params.distance), 0);
            }
            if (messages.str().find("exceeded maximum allowed complexity") != std::string::npos)
                truncated.insert(pf);
        }
        pathfinders.WeedOutEmptyPathFinders();
        pathfinders.Sort();

        std::vector<Hit> hits;
        for (PathFinder *pf = pathfinders.head; pf != 0; pf = pf->next) {
            if (pf->BestPath == 0) continue;
            hits.push_back(make_hit(*pf, evalue_threshold, truncated.count(pf) > 0));
        }
        return hits;
    }

    // Values computed as in PathFinderList::PrintOutSecondList() and
    // PrintOutThirdList() (src/PathFinder.cc).
    static Hit make_hit(PathFinder &pf, double evalue_threshold, bool truncated) {
        Path *path = pf.BestPath;
        FpScore *fps = pf.FpS;

        Hit hit;
        hit.name = detail::strip(fps->Getfpname().peek());
        hit.accession = detail::strip(fps->Getacc().peek());
        hit.description = detail::strip(fps->Getinfo().peek());
        hit.num_motifs = fps->Getnummotifs();
        hit.evalue = DatabaseValues::getMethod() ? path->GetEvalueD() : path->GetEvalueN();
        hit.significant = hit.evalue < evalue_threshold;
        hit.pvalue = path->GetPvalue();
        hit.truncated = truncated;

        float sum_id = 0.0;
        int profile_score = 0;
        int matched = 0;
        std::string graphscan(hit.num_motifs > 0 ? hit.num_motifs : 0, '.');
        for (PathEl *el = path->head; el != 0; el = el->next) {
            MotifScore *motif = el->mxm->motif;
            MatchScore *match = el->mxm->match;
            float id_score = match->Getidscore();
            sum_id += id_score;
            profile_score += match->Getscore();
            matched += 1;
            int number = motif->Getmotnum();
            if (number >= 1 && number <= hit.num_motifs) graphscan[number - 1] = id_score > 30 ? 'I' : 'i';

            MotifMatch m;
            m.number = number;
            m.id_score = id_score;
            m.profile_score = match->Getscore();
            m.pvalue = match->Getpvalue();
            m.sequence = match->Getseq().peek();
            m.length = motif->Getlength();
            m.position = match->Getpos();
            m.low = motif->Getlstart();
            m.high = motif->Gethstart();
            hit.motifs.push_back(m);
        }
        hit.matched_motifs = matched;
        hit.sum_id = sum_id;
        hit.avg_id = matched ? float(sum_id / float(matched)) : sum_id;
        hit.profile_score = profile_score;
        hit.graphscan = graphscan;
        return hit;
    }

    std::unique_ptr<SubstitutionMatrix> matrix_;
    std::unique_ptr<PrintsDbase> dbase_;
};

}  // namespace fpscan

#endif  // FPSCAN_CORE_HPP
