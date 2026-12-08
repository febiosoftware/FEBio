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

#pragma once
#include "FEElasticSolidDomain.h"

//-----------------------------------------------------------------------------
//! Solid-shell domain for 8-node hexahedral elements (HEX8, 2x2x2 Gauss).
//!
//! This is the hex8 counterpart of FEElasticEASShellDomain / FEElasticANSShellDomain.
//! The shell elements of those domains carry a top-surface displacement (u) and a
//! bottom-surface displacement (w) at every node and interpolate through the thickness with
//! (1+eta)/2 and (1-eta)/2. That is exactly the trilinear hex8 interpolation with the
//! bottom face (nodes 0-3, eta = -1) and the top face (nodes 4-7, eta = +1), so here the
//! element simply is a hex8 with three displacement dofs per node. Nothing but the standard
//! displacement dofs is used (no shell dofs, no solid-shell interface logic), which means
//! any number of these elements can be stacked through the thickness and elements in
//! adjacent layers share nodes.
//!
//! The formulation is the one implemented for the shell element:
//!   - ANS (assumed natural strain) for the transverse shear strains E13 and E23
//!     (tying points at the four edge mid-points of the mid-surface) and for the
//!     transverse normal strain E33 (tying points at the four corners of the mid-surface)
//!   - EAS (enhanced assumed strain) with 7 parameters (Vu-Quoc and Tan, CMAME 2003):
//!     4 for the membrane strains (E11, E22, E12) and 3 for E33
//! The enhanced parameters are condensed out at the element level.
//!
//! IMPORTANT: the element's local "thickness" direction is its third natural coordinate,
//! i.e. nodes 0-3 form one face of the shell surface and nodes 4-7 the opposite face.
//! The mesh must be generated accordingly.
//!
//! Usage (febio_spec 4.0):
//!   <MeshDomains>
//!     <SolidDomain name="Part1" mat="Mat1" type="elastic-solid-shell"/>
//!   </MeshDomains>
//! Optional parameters: <eas>1</eas> (default on), <ans>1</ans> (default on).
class FEBIOMECH_API FEElasticSolidShellDomain : public FEElasticSolidDomain
{
public:
	enum { NEAS = 7 };

public:
	FEElasticSolidShellDomain(FEModel* pfem);

	//! initialize domain
	bool Init() override;

	//! serialization
	void Serialize(DumpStream& ar) override;

	//! initialize elements for the next time step
	void PreSolveUpdate(const FETimeInfo& timeInfo) override;

public: // overrides from FEElasticDomain / FEElasticSolidDomain
	//! internal stress forces
	void InternalForces(FEGlobalVector& R) override;

	//! global stiffness matrix of this domain
	void StiffnessMatrix(FELinearSystem& LS) override;

	//! update the element stress
	void UpdateElementStress(int iel, const FETimeInfo& tp) override;

public: // EAS update; called by FESolidSolver2
	//! update the EAS parameters given the displacement increment of this iteration
	void UpdateEAS(vector<double>& ui);

	//! accumulate (binc = true) or commit (binc = false) the increments of the EAS parameters
	void UpdateIncrementsEAS(vector<double>& ui, const bool binc);

protected:
	// what EvaluateElement has to compute
	enum EvalMode { EVAL_STRAIN, EVAL_FORCE, EVAL_TANGENT };

	struct TyingData;
	struct GaussData;
	struct ElemEval;

	//! evaluate the (enhanced) strain, stress and, depending on the mode, the strain-displacement
	//! matrices and tangent, at all integration points of an element. Also evaluates the
	//! element's EAS matrices (fa, Kua, Kaa^-1) when EAS is on.
	void EvaluateElement(FESolidElement& el, int iel, EvalMode mode, ElemEval& ev);

	//! element residual (internal force with the sign convention of the residual vector)
	void ElementInternalForceEAS(FESolidElement& el, int iel, vector<double>& fe);

	//! element stiffness matrix, with the EAS parameters condensed out
	void ElementStiffnessEAS(FESolidElement& el, int iel, matrix& ke);

	//! change in EAS parameters for this element for a given displacement increment
	void EASIncrement(int iel, FESolidElement& el, const vector<double>& ui, double dalpha[NEAS]);

protected:
	// element EAS data that is only valid between the evaluation of the
	// residual/stiffness and the next call to UpdateEAS
	struct EASTransient
	{
		double fa[NEAS];
		double Kaai[NEAS][NEAS];
		double Kua[24][NEAS];
	};
	std::vector<EASTransient>	m_eas;

	// EAS parameters for all elements (NEAS per element)
	std::vector<double>	m_alpha;	//!< current
	std::vector<double>	m_alphat;	//!< at the end of the previous converged time step
	std::vector<double>	m_alphai;	//!< increment accumulated during the current time step

	bool	m_use_eas;	//!< enhanced assumed strains on/off
	bool	m_use_ans;	//!< assumed natural strains on/off

	DECLARE_FECORE_CLASS();
};
