/*This file is part of the FEBio source code and is licensed under the MIT license
 listed below.

 See Copyright-FEBio.txt for details.

 Copyright (c) 2027 University of Utah, The Trustees of Columbia University in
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
#include "HelmholtzEOSReader.h"
#include "HelmholtzTransport.h"
#include <FECore/XMLReader.h>
#include <cmath>
#include <cstring>

namespace {

void append(std::vector<double>& a, const std::vector<double>& b) { a.insert(a.end(), b.begin(), b.end()); }

//! read a list of integers written as numbers
bool appendInt(std::vector<int>& a, const std::vector<double>& b)
{
    for (double x : b) {
        int k = (int) std::lround(x);
        if ((double) k != x) return false;
        a.push_back(k);
    }
    return true;
}

//! read the terms of a power sum n tau^t delta^d exp(-g delta^l)
void readPowerSum(XMLTag& tag, HelmholtzTransport::PowerSum& ps)
{
    ++tag;
    while (tag.isend() == false) {
        std::vector<double> v;
        if      (tag == "T_reducing"  ) tag.value(ps.Tred);
        else if (tag == "rho_reducing") tag.value(ps.rhored);
        else if (tag == "n") { tag.value(v); append(ps.n, v); }
        else if (tag == "t") { tag.value(v); append(ps.t, v); }
        else if (tag == "d") { tag.value(v); append(ps.d, v); }
        else if (tag == "g") { tag.value(v); append(ps.g, v); }
        else if (tag == "l") { tag.value(v); append(ps.l, v); }
        else throw XMLReader::InvalidTag(tag);
        ++tag;
    }
}

//! read the transport section
void readTransport(XMLTag& tag, HelmholtzTransport& tr)
{
    HelmholtzTransport::Viscosity& V = tr.visc;
    HelmholtzTransport::Conductivity& K = tr.cond;
    ++tag;
    while (tag.isend() == false)
    {
        if (tag == "molar_mass") tag.value(tr.M);
        else if (tag == "viscosity")
        {
            // optional: type="IAPWS-2008" (water; the formulation is built in)
            const char* szform = tag.AttributeValue("type", true);
            if (szform) {
                if (strcmp(szform, "IAPWS-2008") == 0) V.iapws = true;
                else throw XMLReader::InvalidAttributeValue(tag, "type", szform);
            }
            if (tag.isleaf()) { ++tag; continue; }
            ++tag;
            while (tag.isend() == false)
            {
                if (tag == "reference") tr.viscosityReference = tag.szvalue();
                else if (tag == "dilute") {
                    const char* sztype = tag.AttributeValue("type");
                    if      (strcmp(sztype, "collision_integral") == 0) V.dilute = HelmholtzTransport::DV_COLLISION_INTEGRAL;
                    else if (strcmp(sztype, "Laesecke-Muzny"    ) == 0) V.dilute = HelmholtzTransport::DV_LAESECKE_MUZNY;
                    else throw XMLReader::InvalidAttributeValue(tag, "type", sztype);
                    ++tag;
                    while (tag.isend() == false) {
                        if      (tag == "C"             ) tag.value(V.C);
                        else if (tag == "c"             ) tag.value(V.c);
                        else if (tag == "sigma"         ) tag.value(V.sigma);
                        else if (tag == "epsilon_over_k") tag.value(V.epsk);
                        else if (tag == "a"             ) tag.value(V.da);
                        else if (tag == "t"             ) tag.value(V.dt);
                        else throw XMLReader::InvalidTag(tag);
                        ++tag;
                    }
                }
                else if (tag == "initial_density") {
                    ++tag;
                    while (tag.isend() == false) {
                        if      (tag == "sigma"         ) tag.value(V.sigma);
                        else if (tag == "epsilon_over_k") tag.value(V.epsk);
                        else if (tag == "b"             ) tag.value(V.b);
                        else if (tag == "t"             ) tag.value(V.bt);
                        else throw XMLReader::InvalidTag(tag);
                        ++tag;
                    }
                }
                else if (tag == "residual") {
                    const char* sztype = tag.AttributeValue("type");
                    if (strcmp(sztype, "power") == 0) { V.residual = HelmholtzTransport::RV_POWER; readPowerSum(tag, V.rp); }
                    else if (strcmp(sztype, "Laesecke-Muzny") == 0) {
                        V.residual = HelmholtzTransport::RV_LAESECKE_MUZNY;
                        ++tag;
                        while (tag.isend() == false) {
                            if      (tag == "c1"    ) tag.value(V.c1);
                            else if (tag == "c2"    ) tag.value(V.c2);
                            else if (tag == "gamma" ) tag.value(V.gamma);
                            else if (tag == "T_t"   ) tag.value(V.Tt);
                            else if (tag == "rho_tL") tag.value(V.rhotL);
                            else throw XMLReader::InvalidTag(tag);
                            ++tag;
                        }
                    }
                    else throw XMLReader::InvalidAttributeValue(tag, "type", sztype);
                }
                else throw XMLReader::InvalidTag(tag);
                ++tag;
            }
        }
        else if (tag == "conductivity")
        {
            // optional: type="IAPWS-2011" (water; the formulation is built in)
            const char* szform = tag.AttributeValue("type", true);
            if (szform) {
                if (strcmp(szform, "IAPWS-2011") == 0) K.iapws = true;
                else throw XMLReader::InvalidAttributeValue(tag, "type", szform);
            }
            if (tag.isleaf()) { ++tag; continue; }
            ++tag;
            while (tag.isend() == false)
            {
                if (tag == "reference") tr.conductivityReference = tag.szvalue();
                else if (tag == "dilute") {
                    const char* sztype = tag.AttributeValue("type");
                    if      (strcmp(sztype, "viscosity_and_power") == 0) K.dilute = HelmholtzTransport::DC_ETA0_AND_POWER;
                    else if (strcmp(sztype, "ratio"              ) == 0) K.dilute = HelmholtzTransport::DC_RATIO;
                    else throw XMLReader::InvalidAttributeValue(tag, "type", sztype);
                    ++tag;
                    while (tag.isend() == false) {
                        if      (tag == "T_reducing") tag.value(K.Tred);
                        else if (tag == "a0"        ) tag.value(K.a0);
                        else if (tag == "scale"     ) tag.value(K.scale);
                        else if (tag == "n"         ) tag.value(K.dn);
                        else if (tag == "t"         ) tag.value(K.dt);
                        else throw XMLReader::InvalidTag(tag);
                        ++tag;
                    }
                }
                else if (tag == "residual") {
                    const char* sztype = tag.AttributeValue("type");
                    if (strcmp(sztype, "power") != 0) throw XMLReader::InvalidAttributeValue(tag, "type", sztype);
                    readPowerSum(tag, K.rp);
                }
                else if (tag == "critical") {
                    const char* sztype = tag.AttributeValue("type");
                    if (strcmp(sztype, "Olchowy-Sengers") != 0) throw XMLReader::InvalidAttributeValue(tag, "type", sztype);
                    K.bcrit = true;
                    ++tag;
                    while (tag.isend() == false) {
                        if      (tag == "R0"   ) tag.value(K.R0);
                        else if (tag == "xi0"  ) tag.value(K.xi0);
                        else if (tag == "Gamma") tag.value(K.Gamma);
                        else if (tag == "gamma") tag.value(K.gam);
                        else if (tag == "nu"   ) tag.value(K.nu);
                        else if (tag == "qD"   ) tag.value(K.qD);
                        else if (tag == "T_ref") tag.value(K.Tref);
                        else if (tag == "refprop_limits") { int k = 0; tag.value(k); K.brefprop = (k != 0); }
                        else throw XMLReader::InvalidTag(tag);
                        ++tag;
                    }
                }
                else throw XMLReader::InvalidTag(tag);
                ++tag;
            }
        }
        else throw XMLReader::InvalidTag(tag);
        ++tag;
    }
}

} // anonymous namespace

bool ReadHelmholtzEOSFile(const char* szfile, HelmholtzEOS& eos, std::string& err)
{
    eos = HelmholtzEOS();
    std::shared_ptr<HelmholtzTransport> tr;

    XMLReader xml;
    if (xml.Open(szfile) == false) { err = std::string("Failed to open Helmholtz coefficient file ") + szfile; return false; }

    try {
        XMLTag tag;
        if (xml.FindTag("helmholtz_eos", tag) == false) { err = std::string("Tag helmholtz_eos not found in ") + szfile; return false; }
        ++tag;
        while (tag.isend() == false)
        {
            if      (tag == "name"        ) eos.name = tag.szvalue();
            else if (tag == "reference"   ) eos.reference = tag.szvalue();
            else if (tag == "R"           ) tag.value(eos.R);
            else if (tag == "Tc"          ) tag.value(eos.Tc);
            else if (tag == "rhoc"        ) tag.value(eos.rhoc);
            else if (tag == "pc"          ) tag.value(eos.pc);
            else if (tag == "T_reducing"  ) tag.value(eos.Tred);
            else if (tag == "rho_reducing") tag.value(eos.rhored);
            else if (tag == "Tmin"        ) tag.value(eos.Tmin);
            else if (tag == "Tmax"        ) tag.value(eos.Tmax);
            else if (tag == "pmax"        ) tag.value(eos.pmax);
            else if (tag == "ideal")
            {
                ++tag;
                while (tag.isend() == false)
                {
                    if (tag == "lead") {
                        ++tag;
                        while (tag.isend() == false) {
                            double v = 0;
                            if      (tag == "a1") { tag.value(v); eos.a1 += v; }
                            else if (tag == "a2") { tag.value(v); eos.a2 += v; }
                            else throw XMLReader::InvalidTag(tag);
                            ++tag;
                        }
                    }
                    else if (tag == "log_tau") { double v = 0; tag.value(v); eos.clog += v; }
                    else if (tag == "power") {
                        std::vector<double> n, t;
                        ++tag;
                        while (tag.isend() == false) {
                            if      (tag == "n") tag.value(n);
                            else if (tag == "t") tag.value(t);
                            else throw XMLReader::InvalidTag(tag);
                            ++tag;
                        }
                        if (n.size() != t.size()) { err = "ideal power terms: n and t must have the same length"; return false; }
                        append(eos.ipn, n); append(eos.ipt, t);
                    }
                    else if (tag == "planck_einstein") {
                        std::vector<double> n, t;
                        ++tag;
                        while (tag.isend() == false) {
                            if      (tag == "n") tag.value(n);
                            else if (tag == "t") tag.value(t);
                            else throw XMLReader::InvalidTag(tag);
                            ++tag;
                        }
                        if (n.size() != t.size()) { err = "Planck-Einstein terms: n and t must have the same length"; return false; }
                        for (size_t i=0; i<n.size(); ++i) {
                            eos.pen.push_back(n[i]); eos.pec.push_back(1); eos.ped.push_back(-1); eos.pet.push_back(-t[i]);
                        }
                    }
                    else if (tag == "planck_einstein_generalized") {
                        std::vector<double> n, c, d, th;
                        ++tag;
                        while (tag.isend() == false) {
                            if      (tag == "n"    ) tag.value(n);
                            else if (tag == "c"    ) tag.value(c);
                            else if (tag == "d"    ) tag.value(d);
                            else if (tag == "theta") tag.value(th);
                            else throw XMLReader::InvalidTag(tag);
                            ++tag;
                        }
                        append(eos.pen, n); append(eos.pec, c); append(eos.ped, d); append(eos.pet, th);
                    }
                    else throw XMLReader::InvalidTag(tag);
                    ++tag;
                }
            }
            else if (tag == "residual")
            {
                ++tag;
                while (tag.isend() == false)
                {
                    if (tag == "power") {
                        std::vector<double> n, d, t, l;
                        ++tag;
                        while (tag.isend() == false) {
                            if      (tag == "n") tag.value(n);
                            else if (tag == "d") tag.value(d);
                            else if (tag == "t") tag.value(t);
                            else if (tag == "l") tag.value(l);
                            else throw XMLReader::InvalidTag(tag);
                            ++tag;
                        }
                        if (l.empty()) l.assign(n.size(), 0);
                        append(eos.rn, n); append(eos.rt, t);
                        if (!appendInt(eos.rd, d) || !appendInt(eos.rl, l)) { err = "residual power terms: d and l must be integers"; return false; }
                    }
                    else if (tag == "gaussian") {
                        std::vector<double> n, d, t, eta, eps, beta, gam;
                        ++tag;
                        while (tag.isend() == false) {
                            if      (tag == "n"      ) tag.value(n);
                            else if (tag == "d"      ) tag.value(d);
                            else if (tag == "t"      ) tag.value(t);
                            else if (tag == "eta"    ) tag.value(eta);
                            else if (tag == "epsilon") tag.value(eps);
                            else if (tag == "beta"   ) tag.value(beta);
                            else if (tag == "gamma"  ) tag.value(gam);
                            else throw XMLReader::InvalidTag(tag);
                            ++tag;
                        }
                        append(eos.gn, n); append(eos.gt, t); append(eos.geta, eta); append(eos.geps, eps);
                        append(eos.gbeta, beta); append(eos.ggam, gam);
                        if (!appendInt(eos.gd, d)) { err = "Gaussian terms: d must be integers"; return false; }
                    }
                    else if (tag == "nonanalytic") {
                        std::vector<double> v[8];
                        const char* sz[8] = { "n", "a", "b", "beta", "A", "B", "C", "D" };
                        ++tag;
                        while (tag.isend() == false) {
                            int k = 0;
                            for (; k<8; ++k) if (tag == sz[k]) { tag.value(v[k]); break; }
                            if (k == 8) throw XMLReader::InvalidTag(tag);
                            ++tag;
                        }
                        append(eos.nn, v[0]); append(eos.na, v[1]); append(eos.nb, v[2]); append(eos.nbeta, v[3]);
                        append(eos.nA, v[4]); append(eos.nB, v[5]); append(eos.nC, v[6]); append(eos.nD, v[7]);
                    }
                    else throw XMLReader::InvalidTag(tag);
                    ++tag;
                }
            }
            else if (tag == "ancillary")
            {
                const char* szname = tag.AttributeValue("name");
                HelmholtzEOS::Ancillary* pa = nullptr;
                if      (strcmp(szname, "pS"  ) == 0) pa = &eos.pS;
                else if (strcmp(szname, "rhoL") == 0) pa = &eos.rhoL;
                else if (strcmp(szname, "rhoV") == 0) pa = &eos.rhoV;
                else throw XMLReader::InvalidAttributeValue(tag, "name", szname);
                HelmholtzEOS::Ancillary& a = *pa;
                a = HelmholtzEOS::Ancillary();
                ++tag;
                while (tag.isend() == false) {
                    int k = 0;
                    if      (tag == "exp"           ) { tag.value(k); a.bexp = (k != 0); }
                    else if (tag == "tau_r"         ) { tag.value(k); a.btau = (k != 0); }
                    else if (tag == "T_r"           ) tag.value(a.Tr);
                    else if (tag == "reducing_value") tag.value(a.ref);
                    else if (tag == "n"             ) tag.value(a.n);
                    else if (tag == "t"             ) tag.value(a.t);
                    else throw XMLReader::InvalidTag(tag);
                    ++tag;
                }
            }
            else if (tag == "transport")
            {
                tr = std::make_shared<HelmholtzTransport>();
                readTransport(tag, *tr);
            }
            else throw XMLReader::InvalidTag(tag);
            ++tag;
        }
    }
    catch (XMLReader::Error& e)
    {
        err = std::string("Error reading ") + szfile + ": " + e.what();
        return false;
    }
    catch (...)
    {
        err = std::string("Error reading ") + szfile;
        return false;
    }
    xml.Close();

    if (eos.Setup(err) == false) { err = std::string(szfile) + ": " + err; return false; }
    if (tr) {
        if (tr->Setup(eos, err) == false) { err = std::string(szfile) + ": transport: " + err; return false; }
        eos.transport = tr;
    }
    return true;
}
