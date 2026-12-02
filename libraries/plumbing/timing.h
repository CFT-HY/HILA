#ifndef TIMING_H
#define TIMING_H

#include "plumbing/defs.h"

namespace hila {

////////////////////////////////////////////////////////////////
/// This file defines timer class and other timing related utilities

struct timer_value {
    double time;   // time accumulated in this timer (in sec)
    int64_t count; // how many times this timer has been used (start - stop interval)
};

// clang-format off
////////////////////////////////////////////////////////////////
///
/// Timers are used to time recurring events.  Usage:
///
///         static timer loop_timer("Loop");
///
///         loop_timer.start();
///            < timed section >
///         loop_timer.stop();
///
/// All timer values are automatically reported on program exit (hila::finishrun calls
/// report_timers())
///
/// On GPUs the timing mode is set by GPU_TIMERS (see params.h):
///   GPU_TIMERS=0 : host clock only; asynchronous kernels are timed where the
///                  GPU happens to be waited for
///   GPU_TIMERS=1 : GPU events (default); measures the GPU timeline between start()
///                  and stop() without synchronizing.  Pending intervals are added
///                  to the timer when they complete, at the latest in value() or report()
///   GPU_TIMERS=2 : synchronize the GPU at start() and stop(), host clock
///
/// Timer can be reset with
///       loop_timer.reset();
///
/// Timer value can be inquired with
///       timer_value tval = loop_timer.value();
/// where timer_value is a struct defined below.
///
///
/// Other time related functions:
///   double hila::gettime();                   - returns the time in seconds from program
///   start void hila::timestamp("message");    - prints msg + current date+time +
///                                               time from start
///
///   void hila::setup_timelimit(long seconds); - sets the cpu time limit (see
///                                               time_to_finish()) 
///   bool hila::time_to_finish();              - to be called periodically
///                                               at a suitable spot in
///                                               the program; returns true if the program
///                                               should exit now.
///
/// Signal handling functions (for SIGUSR1):
///   int hila::signal_status();                - returns the signal SIGUSR1 if set 
///
////////////////////////////////////////////////////////////////
// clang-format on


struct gpu_timer_events; // GPU event bookkeeping, defined in timing.cpp

class timer {
  public:
    /// gpu_timing: use GPU events with GPU_TIMERS=1 (default).
    /// host_timing: always use the host clock (with GPU_TIMERS=2 still synchronized).
    /// Use host_timing for timers around host-side operations (MPI calls, allocation),
    /// which are frequent and need no GPU events.
    enum timing_mode { gpu_timing, host_timing };

  private:
    double t_start, t_total;
    int64_t count; // need more than 32 bits
    std::string label;
    bool is_on, is_error;
    timing_mode mode = gpu_timing;
    bool interval_on_gpu = false;        // current start-stop interval uses GPU events
    gpu_timer_events *gpu_ev = nullptr; // pending GPU event intervals (GPU_TIMERS == 1)

    // add completed GPU intervals to t_total; then wait until at most max_pending remain
    void resolve_gpu_events(size_t max_pending);

  public:
    // initialize timer to this timepoint
    timer() {
        init(nullptr);
    }
    timer(const char *tag, timing_mode m = gpu_timing) : mode(m) {
        init(tag);
    }

    ~timer() {
        remove();
    }

    // timers own GPU event state, no copies
    timer(const timer &) = delete;
    timer &operator=(const timer &) = delete;

    void init(const char *tag);
    void remove();
    void reset();
    double start();
    double stop();
    void error();
    void report(bool print_not_timed = false);

    timer_value value();
};

void report_timers();

/// Called after the GPU device has been chosen: GPU event timers can be used after this
void enable_gpu_timers();

//////////////////////////////////////////////////////////////////
// Prototypes
//////////////////////////////////////////////////////////////////

double gettime();
void inittime();

bool time_to_finish();
void setup_timelimit(const std::string &timestr);
void setup_timelimit(const double seconds);

void timestamp(const char *msg);
void timestamp(const std::string &msg);

// signal handling
void setup_signal_handler();
int signal_status();


} // namespace hila

#endif /* timing */
