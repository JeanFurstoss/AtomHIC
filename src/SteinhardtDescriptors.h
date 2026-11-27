//**********************************************************************************
//*   SteinhardtDescriptors.h                                                             *
//**********************************************************************************
//* This file contains the declaration of the SteinhardtDescriptors class (herited from   *
//* Descriptors) and allowing to compute atomic cluster expansion descriptors      *
//* This implementation uses the PACE (performant implementation of atomic cluster *
//* expansion) as implemented in LAMMPS and based on the work of Lysogorskiy et al.*
//* 2021									   *
//* The implementation is mainly based on the compute_atom method of the 	   *
//* ACEBEvaluator (l.102 ace/ace_b_evaluator.cpp) in ML-PACE			   *
//**********************************************************************************
//* (C) Jan 2025 - Jean Furstoss                                                   *
//*     Université de Poitiers, Institut PPRIME                                    *
//*     UPR CNRS 3346, 86360 Chasseuneuil-du-Poitou, France                        *
//*     jean.furstoss@univ-poitiers.fr                                             *
//* Last modification: J. Furstoss - 28 Janv 2025                                  *
//**********************************************************************************
//* This program is free software: you can redistribute it and/or modify           *
//* it under the terms of the GNU General Public License as published by           *
//* the Free Software Foundation, either version 3 of the License, or              *
//* (at your option) any later version.                                            *
//*                                                                                *
//* This program is distributed in the hope that it will be useful,                *
//* but WITHOUT ANY WARRANTY; without even the implied warranty of                 *
//* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the                  *
//* GNU General Public License for more details.                                   *
//*                                                                                *
//* You should have received a copy of the GNU General Public License              *
//* along with this program.  If not, see <http://www.gnu.org/licenses/>.          *
//**********************************************************************************
//* What is still needed to do here:                                               *
//*	- 						                           *
//**********************************************************************************


#ifndef STEINHARDTDESCRIPTORS_H
#define STEINHARDTDESCRIPTORS_H

#include "AtomHicExport.h"
#include "AtomicSystem.h"
#include "MathTools.h"
#include <string>
#include "Descriptors.h"
#include "ML-PACE/ace/ace_b_basis.h"

class ATOMHIC_EXPORT SteinhardtDescriptors : public Descriptors {
private:
	// Properties of ACE descriptors
	ACEBBasisSet *MyACEBBase = nullptr;
	Array2DLM<ACEComplex> *Qlm = nullptr; 
	unsigned int *NeighMono = nullptr; // number of neighour of atom i of the same type
	// Properties of Steinhardt descriptors (FixedParameters)
	double rc = 5.; // cutoff radius for neighbor research
	int l_sph = 10; // harmonic degree
	std::string SteinhardtStyle = "Mono"; // multi, mono
	std::string AverageStyle = "Multi"; // multi mono
	std::string mode = "Full"; // OneL Full

public:
	// constructors
	SteinhardtDescriptors(AtomicSystem *_MySystem);
	SteinhardtDescriptors(AtomicSystem *_MySystem, std::vector<std::string> _Properties);
	// methods
	void InitACEBBasisSet();
	void ComputeDescriptors();
	void ComputeBondOriParam();
	void ComputeSteinhardtParameters(string mode);
	void ComputeQlm(string mode, string ave_style);
	void AverageSteinhardtMono();
	void AverageSteinhardtMulti();

	void printDescriptorsPropToDatabase(std::ofstream &writefile);
	void setProperties();
	void readProperties(std::vector<std::string> _Properties);
	void readFixedParams();

	// getters
	int get_l_sph(){ return l_sph; }
	double get_rc(){ return rc; }
	std::string getMode(){ return mode; }
	
	// destructor
	~SteinhardtDescriptors();
	
};

#endif
