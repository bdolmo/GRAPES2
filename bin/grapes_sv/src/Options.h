#pragma once

#include "Config.h"

/** @file Command line options. */

namespace sv2 {

/** What to do after reading the command line. */
enum class Action {
    Run,
    ShowHelp,
    ShowVersion
};

/**
 * Read and check the options. Throws if any of them is not valid.
 *
 * :param argc: Number of command-line arguments, including the executable name.
 * :type argc: int
 * :param argv: Command-line argument vector, including the executable name.
 * :type argv: char**
 * :param config: Caller settings, input paths, evidence thresholds and resource limits.
 * :type config: Config&
 *
 * :returns: Read and check the options. Throws if any of them is not valid.
 * :rtype: Action
 */
Action parseOptions(int argc, char** argv, Config& config);

/**
 * Print Help for the current analysis inputs.
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void printHelp();
/**
 * Print Version for the current analysis inputs.
 *
 * :returns: No return value; state changes or output are described above.
 * :rtype: void
 */
void printVersion();

}  // namespace sv2
