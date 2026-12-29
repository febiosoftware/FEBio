/*This file is part of the FEBio source code and is licensed under the MIT license
listed below.

See Copyright-FEBio.txt for details.

Copyright (c) 2021 University of Utah, The Trustees of Columbia University in
the City of New York, and others.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.*/



#include "stdafx.h"
#include "FEBioModuleSection.h"

//-----------------------------------------------------------------------------
//! This function parses the Module section.
//! The Module defines the type of problem the user wants to solve (solid, heat, ...)
//! It is currently only used to allocate the FESolver.
void FEBioModuleSection::Parse(XMLTag &tag)
{
	int nversion = GetFileReader()->GetFileVersion();

	// get the type attribute
	const char* szt = tag.AttributeValue("type");

	// some special case
	const char* szsolver = nullptr;
	if (strcmp(szt, "explicit-solid") == 0) { szt = "solid"; szsolver = "explicit-solid"; }
	else if (strcmp(szt, "CG-solid"  ) == 0) { szt = "solid"; szsolver = "CG-solid"; }

	// For version 2.5 and up the module can only be defined once. A Module section that
	// appears again (e.g. in a file read with Include) is accepted only if it agrees with
	// the module and units already defined, and is otherwise ignored.
	if (nversion >= 0x0205)
	{
		std::string moduleName = GetBuilder()->GetModuleName();
		if (moduleName.empty() == false)
		{
			if (moduleName != szt) throw FEFileException("Module type \"%s\" differs from the model's module \"%s\"", szt, moduleName.c_str());
			if (tag.isempty() || tag.isleaf()) return;
			++tag;
			do {
				if (tag == "units")
				{
					const char* szunits = tag.szvalue();
					const char* szcur = GetFEModel()->GetUnits();
					if (szunits && szunits[0] && szcur && szcur[0] && (strcmp(szunits, szcur) != 0))
						throw FEFileException("Module units \"%s\" differ from the model's units \"%s\"", szunits, szcur);
				}
				++tag;
			} while (!tag.isend());
			return;
		}
	}

	if (szsolver) GetBuilder()->SetDefaultSolver(szsolver);

	GetBuilder()->SetActiveModule(szt);

	if (tag.isempty() || tag.isleaf()) return;

	++tag;
	do {
		if (tag == "units")
		{
			const char* szunits = tag.szvalue();
			GetFEModel()->SetUnits(szunits);
		}
		
		++tag;
	} while (!tag.isend());
}
