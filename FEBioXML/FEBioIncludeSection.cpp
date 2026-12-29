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
#include "FEBioIncludeSection.h"

//-----------------------------------------------------------------------------
//! Parse the Include section (new in version 2.0)
//! This section includes the contents of another FEB file.
void FEBioIncludeSection::Parse(XMLTag& tag)
{
	// see if we need to pre-pend a path
	char szin[512];
	strcpy(szin, tag.szvalue());
	char* ch = strrchr(szin, '\\');
	if (ch==0) ch = strrchr(szin, '/');
	if (ch==0)
	{
		// pre-pend the name with the input path
		snprintf(szin, sizeof(szin), "%s%s", GetFileReader()->GetFilePath(), tag.szvalue());
	}

	// read the file
	if (GetFEBioImport()->ReadFile(szin, false) == false)
	{
		char szerr[256] = { 0 };
		GetFEBioImport()->GetErrorMessage(szerr);
		throw FEFileException("Failed reading included file %s:\n%s", szin, szerr);
	}
}
