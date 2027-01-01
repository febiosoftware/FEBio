/*This file is part of the FEBio source code and is licensed under the MIT license
 listed below.
 
 See Copyright-FEBio.txt for details.
 
 Copyright (c) 2022 University of Utah, The Trustees of Columbia University in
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
#include <FECore/FESurfaceLoad.h>
#include <FECore/FEModelParam.h>

//-----------------------------------------------------------------------------
//! FESurfaceForceUniform is a surface that has a constant (deformation independant)
//! force on it, distributed as a uniform traction
//!
class FESurfaceForceUniform : public FESurfaceLoad
{
public:
    //! constructor
    FESurfaceForceUniform(FEModel* pfem);
    
    //! Set the surface to apply the load to
    void SetSurface(FESurface* ps) override;
    
    // initialization
    bool Init() override;

    void Serialize(DumpStream& ar) override;
    
public:
    //! calculate contact forces
    void LoadVector(FEGlobalVector& R) override;
    
    //! calculate stiffness
    void StiffnessMatrix(FELinearSystem& LS) override;
    
protected:
    double          m_scale;    //!< scale factor for traction
    vec3d           m_force;    //!< vector force
    bool            m_bshellb;  //!< flag to apply force on shell bottom
private:
    void UpdateTraction();

    vec3d           m_traction; //!< calculated uniform traction
    
    DECLARE_FECORE_CLASS();
};
