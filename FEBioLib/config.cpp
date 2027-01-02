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
#include "febio.h"
#include <FECore/XMLReader.h>
#include <FECore/xmltool.h>
#include <FECore/FEModel.h>
#include <FECore/FECoreTask.h>
#include <FECore/FEMaterial.h>
#include <NumCore/MatrixTools.h>
#include <FECore/LinearSolver.h>
#include <FEBioTest/FEMaterialTest.h>
#include <FECore/FEFilesystem.h>
#include "plugin.h"
#include <map>
#include <iostream>

#ifndef WIN32
#include <dlfcn.h>
#endif

namespace febio {

	//-----------------------------------------------------------------------------
	bool parse_tags(XMLTag& tag, bool readPlugins);
	bool parse_default_linear_solver(XMLTag& tag);
	bool parse_import(XMLTag& tag);
	bool parse_import_folder(XMLTag& tag);
    bool parse_repo_plugins(XMLTag& tag);
	bool parse_set(XMLTag& tag);
	bool parse_output_negative_jacobians(XMLTag& tag);
	bool parse_data_folder(XMLTag& tag);
	bool process_aliases(char* szout, const char* szbuf);

	// create a map for the variables (defined with set)
	static std::map<string, string> vars;
	static bool boutput = true;
	static std::string configFolder;	// folder of the configuration file (with trailing separator)

	//-----------------------------------------------------------------------------
	// configure FEBio
	bool Configure(const char* szfile, FEBioConfig& config)
	{
		vars.clear();

		boutput = (config.m_noutput != 0);

		// relative paths in the configuration file are relative to its folder
		configFolder.clear();
		if (szfile)
		{
			std::string sf(szfile);
			size_t n = sf.find_last_of("/\\");
			if (n != std::string::npos) configFolder = sf.substr(0, n + 1);
		}

		// open the configuration file
		XMLReader xml;
		if (xml.Open(szfile) == false)
		{
			fprintf(stderr, "FATAL ERROR: Failed reading FEBio configuration file %s.", szfile);
			return false;
		}

		bool readPlugins = config.readPlugins;

		if (readPlugins)
		{
			// unload all plugins before reading new ones
			FEBioPluginManager& pm = *FEBioPluginManager::GetInstance();
			pm.UnloadAllPlugins();
		}

		// loop over all child tags
		try
		{
			// Find the root element
			XMLTag tag;
			if (xml.FindTag("febio_config", tag) == false) return false;
			const char* szversion = tag.AttributeValue("version");
			if (strcmp(szversion, "3.0") == 0)
			{
				if (!tag.isleaf())
				{
					// Read version 1.0
					++tag;
					do
					{
						// parse the tags
						if (tag == "if_debug")
						{
#ifndef NDEBUG
							++tag;
							if (parse_tags(tag, readPlugins) == false) return false;
							++tag;
#else
							tag.skip();
#endif // NDEBUG
						}
						else if (tag == "if_release")
						{
#ifdef NDEBUG
							++tag;
							if (parse_tags(tag, readPlugins) == false) return false;
							++tag;
#else
							tag.skip();
#endif // NDEBUG
						}
						else if (tag == "print_model_params")
						{
							tag.value(config.m_printParams);
						}
						else if (tag == "show_warnings_and_errors")
						{
							tag.value(config.m_bshowErrors);
						}
						else
						{
							if (parse_tags(tag, readPlugins) == false) return false;
						}

						++tag;
					} 
					while (!tag.isend());
				}
			}
			else
			{
				fprintf(stderr, "FATAL ERROR: Invalid version for FEBio configuration file.");
				return false;
			}
		}
		catch (XMLReader::Error& e)
		{
			fprintf(stderr, "FATAL ERROR: %s\n", e.what());
			return false;
		}
		catch (...)
		{
			fprintf(stderr, "FATAL ERROR: unrecoverable error (line %d)", xml.GetCurrentLine());
			return false;
		}

		xml.Close();

		return true;
	}

	//-----------------------------------------------------------------------------
	bool parse_tags(XMLTag& tag, bool readPlugins)
	{
		if (tag == "set")
		{
			if (parse_set(tag) == false) return false;
		}
		else if (tag == "default_linear_solver")
		{
			if (parse_default_linear_solver(tag) == false) return false;
		}
		else if (tag == "import")
		{
			if (readPlugins)
			{
				if (parse_import(tag) == false) return false;
			}
			else
				tag.skip();
		}
		else if (tag == "import_folder")
		{
			if (readPlugins)
			{
				if (parse_import_folder(tag) == false) return false;
			}
			else tag.skip();
		}
        else if (tag == "repo_plugin_xml")
        {
			if (readPlugins)
			{
				if (parse_repo_plugins(tag) == false) return false;
			}
			else
				tag.skip();
        }
		else if (tag == "output_negative_jacobians")
		{
			if (parse_output_negative_jacobians(tag) == false) return false;
		}
		else if (tag == "data_folder")
		{
			if (parse_data_folder(tag) == false) return false;
		}
		else throw XMLReader::InvalidTag(tag);

		return true;
	}

	//-----------------------------------------------------------------------------
	bool parse_set(XMLTag& tag)
	{
		char szname[256] = { 0 };
		strcpy(szname, tag.AttributeValue("name"));
		string key(szname);
		string val(tag.szvalue());
		vars[key] = val;
		return true;
	}

	//-----------------------------------------------------------------------------
	// folder searched for data files (e.g. fluid coefficient files) that are not
	// found next to the input file; a relative path is relative to the configuration file
	bool parse_data_folder(XMLTag& tag)
	{
		char szbuf[1024] = { 0 };
		process_aliases(szbuf, tag.szvalue());
		std::string folder(szbuf);
		if (folder.empty()) return true;
		bool isAbsolute = (folder[0] == '/') || (folder[0] == '\\') || ((folder.size() > 1) && (folder[1] == ':'));
		if (!isAbsolute) folder = configFolder + folder;
		FEModel::AddDataFolder(folder);
		return true;
	}

	//-----------------------------------------------------------------------------
	bool parse_output_negative_jacobians(XMLTag& tag)
	{
		int n;
		tag.value(n);
		NegativeJacobian::m_maxout = n;
		return true;
	}

	//-----------------------------------------------------------------------------
	bool parse_default_linear_solver(XMLTag& tag)
	{
		const char* szt = tag.AttributeValue("type");

		// read the solver parameters
		FEClassDescriptor* cd = fexml::readParameterList(tag);
		if (cd == nullptr)
		{
			delete cd;
			return false;
		}
		else
		{
			// set this as the default solver
			FECoreKernel& fecore = FECoreKernel::GetInstance();
			fecore.SetDefaultSolver(cd);
		}

		return true;
	}
	
	//-----------------------------------------------------------------------------
	bool process_aliases(char* szout, const char* szbuf)
	{
		bool bok = true;
		char sztmp[64] = { 0 };
		const char* ch = szbuf;
		char* s = szout;
		while (*ch)
		{
			if (*ch == '$')
			{
				++ch;
				if (*ch++ == '(')
				{
					const char* ch2 = strchr(ch, ')');
					if (ch2)
					{
						int l = (int)(ch2 - ch);
						strncpy(sztmp, ch, l);
						sztmp[l] = 0;
						string key(sztmp);
						ch = ch2 + 1;
						std::map<string, string>::iterator it = vars.find(key);
						if (it != vars.end())
						{
							string v = it->second;
							const char* sz = v.c_str();
							while (*sz) *s++ = *sz++;
						}
						else { bok = false; break; }
					}
					else { bok = false; break; }

				}
				else { bok = false; break; }
			}
			else *s++ = *ch++;
		}
		return bok;
	}

	//-----------------------------------------------------------------------------
	bool parse_import(XMLTag& tag)
	{
		// get the file name
		const char* szfile = tag.szvalue();

		// process any aliases
		char szbuf[1024] = { 0 };
		bool bok = process_aliases(szbuf, szfile);

		// load the plugin
		if (bok) febio::ImportPlugin(szbuf);

		return bok;
	}

	//-----------------------------------------------------------------------------
	bool parse_import_folder(XMLTag& tag)
	{
		// get the folder name
		const char* szfolder = tag.szvalue();

		// process any aliases
		char szbuf[1024] = { 0 };
		bool bok = process_aliases(szbuf, szfolder);

		// load the plugin
		if (bok) bok = febio::ImportPluginFolder(szbuf);

		return bok;
	}

    //-----------------------------------------------------------------------------
    bool parse_repo_plugins(XMLTag& tag)
    {
        // get the file name
		const char* szfile = tag.szvalue();

		// process any aliases
		char szbuf[1024] = { 0 };
		bool bok = process_aliases(szbuf, szfile);

		// load the plugin
		if (bok) febio::ImportRepoPlugins(szbuf);

		return bok;
    }

	//-----------------------------------------------------------------------------
	const char* GetFileTitle(const char* szfile)
	{
		const char* ch = strrchr(szfile, '\\');
		if (ch == 0) {
			ch = strrchr(szfile, '/');
			if (ch == 0) ch = szfile; else ch++;
		}
		else ch++;
		return ch;
	}

	//-----------------------------------------------------------------------------
	bool ImportPlugin(const char* szfile)
	{
		const char* sztitle = GetFileTitle(szfile);
		FEBioPluginManager* pPM = FEBioPluginManager::GetInstance();
		PLUGIN_INFO info;
		int nerr = pPM->LoadPlugin(szfile, info);
		switch (nerr)
		{
		case 0: if (boutput) fprintf(stderr, "Success loading plugin %s (version %d.%d.%d)\n", sztitle, info.major, info.minor, info.patch); return true; break;
		case 1:
			fprintf(stderr, "Failed loading plugin %s\n Reason: Failed to load the file.\n\n", szfile);
#ifndef WIN32
			fprintf(stderr, "dlopen failed: %s\n\n", dlerror());
#endif
			break;
		case 2: fprintf(stderr, "Failed loading plugin %s\n Reason: Required plugin function PluginNumClasses not found.\n\n", szfile); break;
		case 3: fprintf(stderr, "Failed loading plugin %s\n Reason: Required plugin function PluginGetFactory not found.\n\n", szfile); break;
		case 4: fprintf(stderr, "Failed loading plugin %s\n Reason: Invalid number of classes returned by PluginNumClasses.\n\n", szfile); break;
		case 5: fprintf(stderr, "Failed loading plugin %s\n Reason: Required plugin function GetSDKVersion not found.\n\n", szfile); break;
		case 6: fprintf(stderr, "Failed loading plugin %s\n Reason: Invalid SDK version.\n\n", szfile); break;
		case 7: fprintf(stderr, "Failed loading plugin %s\n Reason: Plugin is already loaded.\n\n", szfile); break;
		default:
			fprintf(stderr, "Failed loading plugin %s\n Reason: unspecified.\n\n", szfile); break;
		}

		return false;
	}

//-----------------------------------------------------------------------------

bool ImportPluginFolder(const char* szfolder)
{
    // get the default (system-dependant) extension
    #ifdef WIN32
        std::string extension = ".dll";
    #elif __APPLE__
        std::string extension = ".dylib";
    #else
        std::string extension = ".so";
    #endif
    
    for (const auto& entry : fs::directory_iterator(szfolder)) 
    {
        if (fs::is_regular_file(entry.path()) && entry.path().extension() == extension)
        {
            // try to load the plugin
            bool ok = ImportPlugin(entry.path().string().c_str());

            if(!ok) return false;
        }
    }

    return true;
}

void ImportRepoPlugins(const char* szxmlFile)
{
    XMLReader xml;
    if (xml.Open(szxmlFile))
    {
        XMLTag tag;

        if(!xml.FindTag("plugins", tag)) return;

        if(!tag.isleaf())
        {
            ++tag;
            do
            {
                if(tag == "plugin")
                {
                    int ID = tag.AttributeValue("ID", 0);

                    if(!tag.isleaf())
                    {
                        ++tag;
                        do
                        {
                            if (tag == "file")
                            {
                                int main = tag.AttributeValue("main", 1);

                                std::string filePath;
                                tag.value(filePath);

                                if(main == 1)
                                {
                                    ImportPlugin(filePath.c_str());
                                }
                            }
                            ++tag;
                        } while(!tag.isend());
                    }
                }
                ++tag;
            } while(!tag.isend());
        }
    }
}

//-----------------------------------------------------------------------------
FEBIOLIB_API const char* GetPluginName(int allocId)
{
	FEBioPluginManager& pm = *FEBioPluginManager::GetInstance();

	for (int i = 0; i < pm.Plugins(); ++i)
	{
		const FEBioPlugin& pi = pm.GetPlugin(i);
		if (pi.GetAllocatorID() == allocId)
		{
			return pi.GetName();
		}
	}
	return nullptr;
}

//-----------------------------------------------------------------------------
// run an FEBioModel
FEBIOLIB_API bool SolveModel(FEBioModel& fem, const char* sztask, const char* szctrl)
{
	// Make sure we have a task
	if (sztask == nullptr) sztask = "solve";

	// find a task
	FECoreTask* ptask = fecore_new<FECoreTask>(sztask, &fem);
	if (ptask == 0)
	{
		fprintf(stderr, "Don't know how to do task: %s\n", sztask);
		return false;
	}

	// initialize the task
	if (ptask->Init(szctrl) == false)
	{
		fprintf(stderr, "Failed initializing the task: %s\n", sztask);
		return false;
	}

	// run the task
	bool bret = true;
	try {
		bret = ptask->Run();
	}
	catch (std::exception e)
	{
		fprintf(stderr, "\nException detected: %s\n\n", e.what());
		bret = false;
	}

	return bret;
}

//-----------------------------------------------------------------------------
// run an FEBioModel
FEBIOLIB_API int RunModel(FEBioModel& fem, CMDOPTIONS* ops)
{
	// set options that were passed on the command line
	if (ops)
	{
		fem.SetDebugLevel(ops->ndebug);
		fem.SetDumpLevel(ops->dumpLevel);

		// set the output filenames
		fem.SetLogFilename(ops->szlog);
		fem.SetPlotFilename(ops->szplt);
		fem.SetDumpFilename(ops->szdmp);
	}

	// read the input file if specified
	int nret = 0;
	if (ops && ops->szfile[0])
	{
		// read the input file
		if (fem.Input(ops->szfile) == false) nret = 1;
	}

	// solve the model with the task and control file
	if (nret == 0)
	{
		const char* sztask = (ops && ops->sztask[0] ? ops->sztask : nullptr);
		const char* szctrl = (ops && ops->szctrl[0] ? ops->szctrl : nullptr);
		bool b = febio::SolveModel(fem, sztask, szctrl);
		nret = (b ? 0 : 1);
	}

	return nret;
}

// write a matrix to file
bool write_hb(CompactMatrix& K, const char* szfile, int mode)
{
	return NumCore::write_hb(K, szfile, mode);
}

// print matrix sparsity pattern to svn file
void print_svg(CompactMatrix* m, std::ostream &out, int i0, int j0, int i1, int j1)
{
	NumCore::print_svg(m, out, i0, j0, i1, j1);
}

// write a vector to file
bool write_vector(const vector<double>& a, const char* szfile, int mode)
{
	return NumCore::write_vector(a, szfile, mode);
}

bool RunMaterialTest(FEMaterial* mat, double simtime, int steps, double strain, const char* sztest, std::vector<pair<double, double> >& out)
{
	FEModel fem;

	FEMaterial* matcopy = dynamic_cast<FEMaterial*>(CopyFEBioClass(mat, &fem));
	if (matcopy == nullptr) return false;

	fem.AddMaterial(matcopy);

	FECoreKernel& febio = FECoreKernel::GetInstance();

	FEMaterialTest diag(&fem);
	diag.SetOutputFileName(nullptr);

	FEDiagnosticScenario* s = diag.CreateScenario(sztest);
	s->GetParameterList();
	s->SetParameter<double>("strain", strain);

	FEAnalysis* step = fem.GetStep(0);
	step->m_ntime = steps;
	step->m_dt0 = simtime / steps;
	fem.SetCurrentStepIndex(0);

	if (diag.Init() == false) return false;

	if (fem.Init() == false) return false;

	bool b = diag.Run();

	if (b)
	{
		out = diag.GetOutputData();
	}

	return b;
}

} // namespace febio
