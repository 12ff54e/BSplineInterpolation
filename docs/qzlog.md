# qzlog

`include/qzlog.hpp` is a standalone C++11 logger with no spline dependencies.
Copy the header into another project or use the installed header directly.

```cpp
#include <qzlog.hpp>

qzlog::Logger logger{qzlog::Level::INFO};
QZLOG_INFO(logger, "Created ", count, " coefficients");
QZLOG_DEBUG(logger, "Residual: ", compute_residual());
```

Use logging calls inside functions. Arguments concatenate without added spaces
or separators. Each value must support insertion into `std::ostream`.
Manipulators such as `std::setprecision(17)` work; use `'\n'` instead of an
unresolved overloaded function such as `std::endl` in a variadic call.

## Filtering and formatting

Levels, in order, are `TRACE`, `DEBUG`, `INFO`, `WARN`, `ERR`, and `OFF`.
`ERR` prints as `ERROR`; the shorter enum name avoids the Windows `ERROR` macro.
A logger starts at `INFO`. `logger.set_level(level)` changes its runtime
threshold; `OFF` disables output. `logger.level()` reads the threshold and
`logger.enabled(level)` tests a severity. `OFF` is never an emitted severity.
Errors are messages; they do not terminate the program or throw exceptions.

`QZLOG_TRACE`, `QZLOG_DEBUG`, `QZLOG_INFO`, `QZLOG_WARN`, and `QZLOG_ERROR`
evaluate the logger expression once. They defer all message arguments until
the runtime filter accepts the record. Runtime suppression still requires
valid C++ expressions. Do not put work needed by the application in logging
arguments, or depend on the order in which C++11 evaluates those arguments.

Define `QZLOG_COMPILED_LEVEL` before the first include to remove lower-level
macro calls at preprocessing time:

```cpp
#define QZLOG_COMPILED_LEVEL QZLOG_LEVEL_WARN
#include <qzlog.hpp>
```

The default is `QZLOG_LEVEL_TRACE`. Constants also exist for `DEBUG`, `INFO`,
`WARN`, `ERROR`, and `OFF`. This is a numeric threshold: `0` means trace, not
disabled. Excluded calls discard both logger and message expressions, even
if they contain undeclared names. Use consistent configuration in all
translation units that share inline functions or template definitions.

For a whole dump, use the corresponding `_LAZY` macro. It supplies an isolated
stream and skips both callback construction and its body when filtered:

```cpp
QZLOG_DEBUG_LAZY(logger, [&](std::ostream& out) {
    out << std::setprecision(17);
    for (const auto& value : values) { qzlog::append(out, value, ' '); }
});
```

The class also works without macros:

```cpp
bool emitted = logger.log(qzlog::Level::DEBUG,
                          {__FILE__, __func__, __LINE__},
                          [&](std::ostream& out) {
    qzlog::append(out, "Residual: ", compute_residual());
});
bool written = logger.write(qzlog::Level::INFO, {}, text.data(), text.size());
```

Direct calls obey the runtime threshold but not `QZLOG_COMPILED_LEVEL`.
`write()` accepts existing bytes; arguments to an ordinary function call
evaluate before it starts. `log()` defers its callback body, but the expression
that constructs the callback evaluates before the call. Macro arguments use
the lazy path and capture the caller's file, function, and line.

## Sinks and lifetimes

A sink has this signature:

```cpp
bool sink(const qzlog::Record& record, void* context);
```

`Record` contains `level`, `source`, `message`, and `size`. `Source` contains
`file`, `function`, and `line`. Message length is explicit and may include
null bytes. The callback borrows the record, its fields, and the caller-owned
context; copy any data needed after the callback returns.

```cpp
logger.set_sink(my_sink, &context);
logger.set_sink(qzlog::file_sink, file);  // Borrow a FILE*.
logger.set_sink(nullptr);               // Restore stderr.
```

The constructor also accepts `(level, sink, context)`. A null sink selects
`file_sink` with stderr, ignoring the context. The file sink prefixes each
record with `[LEVEL] `, adds a newline if needed, and writes it in one
`fwrite` call. It does not print source locations, flush, or close the file.
Custom sinks can choose another format or destination.

Configure or replace the sink only when no logging calls are active. Keep the
context alive until all calls using it finish. Logging calls may run
concurrently, and the runtime level may change concurrently. Each call formats
locally, then the logger serializes sink callbacks. Different logger instances
have independent locks; a shared custom sink must provide its own locking.

`Logger` cannot be copied or moved. Destroy owned loggers after their writers
finish. `qzlog::default_logger()` provides an optional shared instance, retained
until process exit so static destructors can still log. Its custom context
must also survive those late calls, or the application must restore the
default sink before destroying the context. Programs that need explicit
cleanup can own their logger instead. There is no asynchronous worker or
pending-message queue.

`log()` and `write()` return true when the sink reports success. False means
filtering, recursive logging, invalid message input, or a formatting/output
failure. Success does not promise durable storage. Macros ignore this result.
Formatting and sink exceptions do not escape these operations; macros also
contain exceptions from logger lookup and message argument evaluation.
Direct callers remain responsible for evaluating their own arguments safely.
The stream throws on formatting errors so partial records are not submitted.

Recursive logging on the same thread is suppressed during formatting and sink
execution, including calls through another logger or translation unit. Sinks
must not log, reconfigure a logger, or wait for another thread to log through
the same logger. The library does not try to report logger failures by logging
another message.

## Single-header and separate compilation

Ordinary inclusion defines inline functions. No implementation source or
library link is needed beyond the platform's C++ threading support.

For separate compilation, define `QZLOG_SEPARATE_COMPILATION` in **every**
translation unit using the header, including the implementation source.
Define `QZLOG_IMPLEMENTATION` in exactly one of them:

```cpp
// qzlog.cpp; QZLOG_SEPARATE_COMPILATION is supplied by the build.
#define QZLOG_IMPLEMENTATION
#include <qzlog.hpp>
```

Compile and link that source into the program. The implementation source may
include declarations first, then define `QZLOG_IMPLEMENTATION` and include
the header again. Templates remain in the header. Do not mix inline and
separate modes in one program. Both modes share default logger and recursion
state across translation units in a linked module; separate shared libraries
may need an explicitly shared logger and careful symbol visibility.

The implementation uses host streams, synchronization, and callbacks. It is
for host logging; device-side CUDA logging is outside this API.
