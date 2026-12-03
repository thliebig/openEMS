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

#ifndef STDIO_CONTROL_H
#define STDIO_CONTROL_H

#include <sstream>
#include <string>
#include <utility>
#include <vector>

//! One status record of the --stdio-control protocol: a JSON object, built field by field
class ControlRecord
{
public:
	//! A record of the kind \a rec ("phase", "progress", ...)
	explicit ControlRecord(const char* rec);

	ControlRecord& Add(const char* key, double val);   //!< not finite: null
	ControlRecord& Add(const char* key, int val);
	ControlRecord& Add(const char* key, unsigned int val);
	ControlRecord& Add(const char* key, long long val);
	ControlRecord& Add(const char* key, bool val);
	ControlRecord& Add(const char* key, const char* val);
	ControlRecord& Add(const char* key, const std::string& val);
	ControlRecord& Add(const char* key, const std::vector<unsigned int>& val);
	ControlRecord& Add(const char* key, const std::vector<std::string>& val);
	ControlRecord& Add(const char* key, const std::vector<std::pair<double, double>>& val);   //!< [[a, b], ...]
	ControlRecord& AddNull(const char* key);

	//! The JSON object
	std::string str() const;

protected:
	std::ostringstream m_json;
	void Key(const char* key);
	void String(const std::string& val);
};

/*!
  The --stdio-control protocol between openEMS and a program that runs it, e.g. openems-run.

  Status records go to stdout, each a line "@openEMS {...}" between the normal output, a JSON
  object with "rec" giving its kind: hello, phase (read, setup, run, postprocess, done), setup,
  probe, progress, fd_dump, ack, error and end. Commands come from stdin, one per line: stop, dump-fd,
  end-criteria <dB>|none, max-timesteps <n>, status. The end of stdin is a stop. openEMS::RunFDTD()
  applies the commands and writes the records; python/openEMS/run.py reads them.
  */
namespace StdioControl
{
	//! The protocol version, in the "hello" record
	const int PROTOCOL = 1;
	//! The marker that starts every record line
	const char MARKER[] = "@openEMS ";
	//! The commands, for help texts and error messages
	const char COMMANDS[] = "stop, dump-fd, end-criteria <dB>|none, max-timesteps <n>, status";

	//! Switch it on (only once): the "hello" record, and a thread reading the commands from stdin
	void Enable();
	//! Whether Enable() was called
	bool Enabled();
	//! Write a record on a line of its own, after the output printed before it
	void Write(const ControlRecord& rec);
	//! Whether commands are waiting, cheap
	bool HasCommands();
	//! The commands read since the last call, in their order; an empty string is the end of stdin
	std::vector<std::string> TakeCommands();
}

#endif // STDIO_CONTROL_H
