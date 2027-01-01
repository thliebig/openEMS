/*
*	Copyright (C) 2010 Thorsten Liebig (Thorsten.Liebig@gmx.de)
*
*	This program is free software: you can redistribute it and/or modify
*	it under the terms of the GNU General Public License as published by
*	the Free Software Foundation, either version 3 of the License, or
*	(at your option) any later version.
*
*	This program is distributed in the hope that it will be useful,
*	but WITHOUT ANY WARRANTY; without even the implied warranty of
*	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
*	GNU General Public License for more details.
*
*	You should have received a copy of the GNU General Public License
*	along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

#ifndef USEFUL_H
#define USEFUL_H

#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>
#include <string>

//! Calc the nyquist number of timesteps for a given frequency and timestep
unsigned int CalcNyquistNum(double fmax, double dT);

//! Calc the highest frequency allowed for a given nyquist number of timesteps and timestep
double CalcNyquistFrequency(unsigned int nyquist, double dT);

//! Number of threads this process can usefully run in parallel: the visible CPUs,
//! limited by the CPU affinity and a cgroup CPU quota (e.g. a container or systemd
//! unit with a CPU limit). Falls back to hardware_concurrency() where none of that
//! applies or cannot be determined (non-Linux). Limited further by SetThreadLimit().
unsigned int AvailableThreads();

//! The physical cores among the CPUs of this process (SMT siblings counted once), at most MachineThreads(); MachineThreads() if the system does not say
unsigned int PhysicalCores();

#if defined(_WIN32)
//! The CPUs this process may run on, a bit each; all bits with several processor groups or if the system does not say
uint64_t ProcessAffinity();
#endif

//! Limit AvailableThreads() to n threads (the numThreads option); 0 removes the limit
void SetThreadLimit(unsigned int n);

//! The memory this process can still allocate without swapping, in bytes; 0 if the system does not say
/*!
  Linux: MemAvailable of /proc/meminfo, limited by a cgroup memory limit (a container, a batch
  job). Windows: the available physical memory. macOS: the physical memory, as the free and
  inactive pages leave out what the memory compressor and the file cache give way to.
  OPENEMS_AVAILABLE_MEMORY (bytes) replaces it, for testing.
  */
size_t AvailableMemory();

//! Run \a fn(thread, begin, end) on up to \a numThreads threads, [0, \a count) split into consecutive ranges in thread order
/*!
  Fewer threads if \a count is smaller, on the calling thread if only one; \a thread numbers
  them from 0, so results kept per thread and joined in thread order are in the order of
  the serial loop. An exception of a thread is rethrown after all have ended.
  */
void ParallelFor(size_t count, unsigned int numThreads, const std::function<void(unsigned int thread, size_t begin, size_t end)>& fn);

//! Run \a fn(thread, i) for each i in [0, \a count) on up to \a numThreads threads, the items handed out one by one as the threads get done (for items of uneven cost); an exception is rethrown as by ParallelFor()
void ParallelForEach(size_t count, unsigned int numThreads, const std::function<void(unsigned int thread, size_t i)>& fn);

//! Calculate an optimal job distribution to a given number of threads. Will return a vector with the jobs for each thread.
std::vector<unsigned int> AssignJobs2Threads(unsigned int jobs, unsigned int nrThreads, bool RemoveEmpty=false);

std::vector<float> SplitString2Float(std::string str, std::string delimiter=",");
std::vector<double> SplitString2Double(std::string str, std::string delimiter=",");

bool CrossProd(const double* v1, const double* v2, double* out);
double ScalarProd(const double* v1, const double* v2);

double Determinant(const double* mat);
double* Invert(const double* in, double* out);

int LinePlaneIntersection(const double *p0, const double* p1, const double* p2, const double* l_start, const double* l_stop, double* is_point, double &dist);

#if defined(_WIN32) && !defined(__GNUC__)
int gettimeofday(struct timeval* tp, struct timezone* tzp);
#endif // defined(_WIN32) && !defined(__GNUC__)

#endif // USEFUL_H
