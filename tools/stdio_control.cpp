/*
*	Copyright (C) 2026 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

#include "stdio_control.h"

#include <atomic>
#include <cerrno>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <locale>
#include <mutex>
#include <thread>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <process.h>
#define STDIO_CONTROL_PID _getpid()
#else
#include <unistd.h>
#define STDIO_CONTROL_PID getpid()
#endif

ControlRecord::ControlRecord(const char* rec)
{
	// a decimal point whatever the locale, and enough digits for a timestep in seconds
	m_json.imbue(std::locale::classic());
	m_json << std::setprecision(10);
	m_json << "{\"rec\": \"" << rec << "\"";
}

void ControlRecord::Key(const char* key)
{
	m_json << ", \"" << key << "\": ";
}

ControlRecord& ControlRecord::Add(const char* key, double val)
{
	if (!std::isfinite(val))
		return AddNull(key);
	Key(key);
	m_json << val;
	return *this;
}

ControlRecord& ControlRecord::Add(const char* key, int val)
{
	Key(key);
	m_json << val;
	return *this;
}

ControlRecord& ControlRecord::Add(const char* key, unsigned int val)
{
	Key(key);
	m_json << val;
	return *this;
}

ControlRecord& ControlRecord::Add(const char* key, long long val)
{
	Key(key);
	m_json << val;
	return *this;
}

ControlRecord& ControlRecord::Add(const char* key, bool val)
{
	Key(key);
	m_json << (val ? "true" : "false");
	return *this;
}

ControlRecord& ControlRecord::Add(const char* key, const char* val)
{
	return Add(key, std::string(val));
}

ControlRecord& ControlRecord::Add(const char* key, const std::string& val)
{
	Key(key);
	String(val);
	return *this;
}

void ControlRecord::String(const std::string& val)
{
	m_json << '"';
	for (unsigned char c : val)
	{
		switch (c)
		{
		case '"': m_json << "\\\""; break;
		case '\\': m_json << "\\\\"; break;
		case '\n': m_json << "\\n"; break;
		case '\r': m_json << "\\r"; break;
		case '\t': m_json << "\\t"; break;
		default:
			if (c<0x20)
				m_json << "\\u" << std::hex << std::setw(4) << std::setfill('0') << (int)c << std::dec << std::setfill(' ');
			else
				m_json << c;
		}
	}
	m_json << '"';
}

ControlRecord& ControlRecord::Add(const char* key, const std::vector<unsigned int>& val)
{
	Key(key);
	m_json << '[';
	for (size_t n=0; n<val.size(); ++n)
		m_json << (n ? ", " : "") << val[n];
	m_json << ']';
	return *this;
}

ControlRecord& ControlRecord::Add(const char* key, const std::vector<std::string>& val)
{
	Key(key);
	m_json << '[';
	for (size_t n=0; n<val.size(); ++n)
	{
		if (n)
			m_json << ", ";
		String(val[n]);
	}
	m_json << ']';
	return *this;
}

ControlRecord& ControlRecord::Add(const char* key, const std::vector<std::pair<double, double>>& val)
{
	Key(key);
	m_json << '[';
	for (size_t n=0; n<val.size(); ++n)
		m_json << (n ? ", [" : "[") << val[n].first << ", " << val[n].second << ']';
	m_json << ']';
	return *this;
}

ControlRecord& ControlRecord::AddNull(const char* key)
{
	Key(key);
	m_json << "null";
	return *this;
}

std::string ControlRecord::str() const
{
	return m_json.str() + "}";
}

namespace
{
std::atomic<bool> g_enabled(false);
std::once_flag g_enable_once;
std::mutex g_commands_mutex;
std::vector<std::string> g_commands;
std::atomic<bool> g_has_commands(false);

void AddCommand(std::string line)
{
	// also from a Windows console or a file with CRLF line ends
	while (!line.empty() && ((line.back()=='\r') || (line.back()==' ') || (line.back()=='\t')))
		line.pop_back();
	size_t start = line.find_first_not_of(" \t");
	if (start==std::string::npos)
		return;   // an empty line is no command
	std::lock_guard<std::mutex> lock(g_commands_mutex);
	g_commands.push_back(line.substr(start));
	g_has_commands = true;
}

//! Read up to \a size bytes from stdin; 0 at its end or on an error
size_t ReadStdin(char* buf, size_t size)
{
#ifdef _WIN32
	DWORD n = 0;
	if (!ReadFile(GetStdHandle(STD_INPUT_HANDLE), buf, (DWORD)size, &n, NULL))
		return 0;
	return n;
#else
	while (true)
	{
		ssize_t n = read(STDIN_FILENO, buf, size);
		if (n>=0)
			return (size_t)n;
		if (errno!=EINTR)
			return 0;
	}
#endif
}

void ReadCommands()
{
	// the file descriptor, not std::cin: a thread blocked in std::cin holds the lock of the C
	// stdin, and exit() would wait for it while flushing the C streams, until stdin ends
	std::string pending;
	char buf[1024];
	size_t n;
	while ((n = ReadStdin(buf, sizeof(buf))) > 0)
	{
		pending.append(buf, n);
		size_t end;
		while ((end = pending.find('\n'))!=std::string::npos)
		{
			AddCommand(pending.substr(0, end));
			pending.erase(0, end+1);
		}
	}
	if (!pending.empty())
		AddCommand(pending);
	// the end of stdin: the program that started openEMS is gone, or closed it on purpose
	std::lock_guard<std::mutex> lock(g_commands_mutex);
	g_commands.push_back(std::string());
	g_has_commands = true;
}
}

void StdioControl::Enable()
{
	std::call_once(g_enable_once, []()
	{
		g_enabled = true;
		ControlRecord hello("hello");
		hello.Add("protocol", PROTOCOL);
		hello.Add("version", GIT_VERSION);
		hello.Add("pid", (long long)STDIO_CONTROL_PID);
		Write(hello);
		// blocks in reading stdin for the rest of the process
		std::thread(ReadCommands).detach();
	});
}

bool StdioControl::Enabled()
{
	return g_enabled;
}

void StdioControl::Write(const ControlRecord& rec)
{
	// what was printed before comes first, on stderr as well
	std::cerr.flush();
	std::cout.flush();
	std::cout << MARKER << rec.str() << std::endl;
}

bool StdioControl::HasCommands()
{
	return g_has_commands;
}

std::vector<std::string> StdioControl::TakeCommands()
{
	std::lock_guard<std::mutex> lock(g_commands_mutex);
	std::vector<std::string> cmds;
	cmds.swap(g_commands);
	g_has_commands = false;
	return cmds;
}
