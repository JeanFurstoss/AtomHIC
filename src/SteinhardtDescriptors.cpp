//**********************************************************************************
//*   SteinhardtDescriptors.cpp                                                    *
//**********************************************************************************
//* This file contains the implementation of the SteinhardtDescriptors class       *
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


#include "SteinhardtDescriptors.h"
#include "AtomHicConfig.h"
#include <cmath>
#include <complex>
#include <omp.h>
#include <iomanip>
#include <filesystem>

using namespace std; 

SteinhardtDescriptors::SteinhardtDescriptors(AtomicSystem *_MySystem):Descriptors(_MySystem){
	this->name = "SteinhardtACE";
	readFixedParams();
	setProperties();
	InitACEBBasisSet();
	ComputeDescriptors();
}

SteinhardtDescriptors::SteinhardtDescriptors(AtomicSystem *_MySystem, vector<string> _Properties):Descriptors(_MySystem, _Properties){
	this->name = "ACE";
	readProperties(_Properties);
	setProperties();
	InitACEBBasisSet();
	ComputeDescriptors();
}

void SteinhardtDescriptors::InitACEBBasisSet(){
	BBasisConfiguration config;
	config.deltaSplineBins = 0.001;
	config.is_sort_functions = false;

	BBasisFunctionsSpecificationBlock block;
	block.block_name = "X";
	block.elements_vec = {"X"};
	block.number_of_species = 1;
	block.mu0 = "0";
	block.rankmax = 2;
	block.lmaxi = l_sph;
	block.nradmaxi = 1;
	block.ndensityi = 1;
	block.npoti = "FinnisSinclair";
	block.fs_parameters = {1., 1.};
	block.radbase = "ChebExpCos";
	block.nradbaseij = 1;
	block.radparameters = {3.0};
	block.radcoefficients.resize(1);
	for(unsigned int l=0;l<=l_sph;l++){
		block.radcoefficients[0].push_back({1.0});
	}
	block.rcutij = rc;
	block.dcutij = 0.01;
	block.NameOfCutoffFunctionij = "cos";
	for(unsigned int l=0;l<=l_sph;l++){
		BBasisFunctionSpecification func;
		func.elements = {"X", "X", "X"};
		func.ns = {1, 1};
		func.ls = {(LS_TYPE)l, (LS_TYPE)l};
		func.LS = {};
		func.coeffs = {1.0};
		block.funcspecs.push_back(func);
	}
	config.funcspecs_blocks.push_back(block);
	if( MyACEBBase ) delete MyACEBBase;
	MyACEBBase = new ACEBBasisSet(config);
}

void SteinhardtDescriptors::ComputeDescriptors(){
	// Bond orientational parameter
	if( mode == "OneL" ){
		cout << "Computing bond orientational parameter" << endl;
		ComputeBondOriParam();
		cout << "Done" << endl;
		return;
	}
	// Steinhardt style
	if( SteinhardtStyle != "Mono" && SteinhardtStyle != "Multi" ){
		cerr << "The Steinhardt parameter style to print has not been recognized" << endl;
	       	cerr << "Possible styles : " << endl;
		cerr << "Mono : Classic Steinhardt parameters using ions of the same species" << endl;
		cerr << "Multi : Classic Steinhardt parameters using all ion types" << endl;
		exit(EXIT_FAILURE);
	}
	if( AverageStyle == "none" ){
		cout << "Computing Steinhardt parameters" << endl;
		ComputeSteinhardtParameters(SteinhardtStyle);
	}else{
		if( AverageStyle != "Multi" && AverageStyle != "Mono" && AverageStyle != "none" ){
			cerr << "The Steinhardt average style has not been recognized" << endl;
	       		cerr << "Possible styles : " << endl;
			cerr << "Mono : Qlm parameters are averaged over ions of the same species" << endl;
			cerr << "Multi : Qlm parameters are averaged over all ion types" << endl;
			cerr << "none : Classical Steinhardt parameters (not averaged)" << endl;
			exit(EXIT_FAILURE);
		}else{
			cout << "Computing Qlm" << endl;
			ComputeQlm(SteinhardtStyle,AverageStyle);
			cout << "Averaging Qlm" << endl;
			if( AverageStyle == "Multi" ) AverageSteinhardtMulti();
			else if( AverageStyle == "Mono" ) AverageSteinhardtMono();
		}
	}
	cout << "Done" << endl;
}

void SteinhardtDescriptors::ComputeBondOriParam(){
	// search neighbours
	if( !MySystem->getIsNeighbours() || MySystem->get_current_rc() != rc ){
		MySystem->searchNeighbours(rc);
	}
	unsigned int nbNMax = MySystem->getNbMaxN();
	unsigned int *Malpha = new unsigned int[nbDatTot*(nbNMax+1)];
	ACEComplex *current_Qlm = new ACEComplex[nbDatTot*(l_sph+1)];
	double *Calpha = new double[nbDatTot];
	_Descriptors = new double[nbDatTot];
	//AreDescriptorsMine = true;
	dim = 1;
	#pragma omp parallel
{
	auto sph_harm = MyACEBBase->spherical_harmonics;
	double xpos, ypos, zpos, xp, yp, zp, norm, ql_squared, r_norm;
	long unsigned int indN1, indN2, indN3, ind1, ind2, ind3, indQlm;
	unsigned int id;
	#pragma omp for schedule(static)
	for(unsigned int i=0;i<nbDatTot;i++){
		for(unsigned int m=0;m<=l_sph;m++) current_Qlm[i*(l_sph+1)+m] = 0.;
		const Array2DLM<ACEComplex> &ylm = sph_harm.ylm;
		xpos = MySystem->getWrappedPos(i).x;
		ypos = MySystem->getWrappedPos(i).y;
		zpos = MySystem->getWrappedPos(i).z;
		Calpha[i] = 0; 
		indN1 = (long unsigned int) i * ((long unsigned int) nbNMax + (long unsigned int) 1 );
                indN3 = (long unsigned int) i * (long unsigned int) nbNMax * (long unsigned int) 3 ;
		Malpha[indN1] = 0; 
		for(unsigned int j_loop=0;j_loop<MySystem->getNeighbours(indN1);j_loop++){
                        indN2 = indN1 + (long unsigned int) j_loop + (long unsigned int) 1;
                        id = MySystem->getNeighbours(indN2);
                        ind1 = indN3 + (long unsigned int) j_loop * (long unsigned int) 3;
                        ind2 = ind1 + (long unsigned int) 1;
                        ind3 = ind2 + (long unsigned int) 1;
			// get distance vector
			xp = MySystem->getWrappedPos(id).x+MySystem->getCLNeighbours(ind1)*MySystem->getH1()[0]+MySystem->getCLNeighbours(ind2)*MySystem->getH2()[0]+MySystem->getCLNeighbours(ind3)*MySystem->getH3()[0]-xpos;
			yp = MySystem->getWrappedPos(id).y+MySystem->getCLNeighbours(ind1)*MySystem->getH1()[1]+MySystem->getCLNeighbours(ind2)*MySystem->getH2()[1]+MySystem->getCLNeighbours(ind3)*MySystem->getH3()[1]-ypos;
			zp = MySystem->getWrappedPos(id).z+MySystem->getCLNeighbours(ind1)*MySystem->getH1()[2]+MySystem->getCLNeighbours(ind2)*MySystem->getH2()[2]+MySystem->getCLNeighbours(ind3)*MySystem->getH3()[2]-zpos;

			r_norm = sqrt(xp*xp + yp*yp + zp*zp);
			xp /= r_norm;
			yp /= r_norm;
			zp /= r_norm;
			
			sph_harm.compute_ylm(xp, yp, zp, l_sph);
			for(unsigned int m=0;m<=l_sph;m++){
				indQlm = i*(l_sph+1)+m;
				current_Qlm[indQlm] += ylm(l_sph,m); //accumulation sum over neighbours
			}

			// Store the neighbour index into Malpha if it is of the same specy
			if( MySystem->getAtom(i).type_uint == MySystem->getAtom(id).type_uint ){
				Malpha[indN1] += 1;
				indN2 = indN1 + (long unsigned int) Malpha[i*(nbNMax+1)];
				Malpha[indN2] = id;
			}
		}
		// compute normalization factors
		ql_squared = 0.;
		for(unsigned int m=0;m<=l_sph;m++){
			indQlm = i*(l_sph+1)+m;
        		norm = current_Qlm[indQlm].real * current_Qlm[indQlm].real + current_Qlm[indQlm].img  * current_Qlm[indQlm].img;
        		if(m == 0)
            			ql_squared += norm;
        		else
            			ql_squared += 2. * norm;
    		}
		Calpha[i] = sqrt(ql_squared);
	}

	unsigned int NId1, nbN;
	long unsigned int NId2;
	#pragma omp for schedule(static)
	for(unsigned int i=0;i<nbDatTot;i++){
		_Descriptors[i] = 0.;
		indN1 = (long unsigned int) i * ((long unsigned int) nbNMax + (long unsigned int) 1 );
		nbN = Malpha[indN1];
		for(unsigned int j=0;j<nbN;j++){
                        indN2 = indN1 + (long unsigned int) j + (long unsigned int) 1;
			NId1 = Malpha[indN2];
			for(unsigned int m=0;m<=l_sph;m++){
				NId2 = NId1*(l_sph+1)+m;
				indQlm = i*(l_sph+1)+m;
        			norm = ( current_Qlm[indQlm].real * current_Qlm[NId2].real + current_Qlm[indQlm].img  * current_Qlm[NId2].img ) / ( Calpha[NId1] * Calpha[i] );
        			if(m == 0)
            				_Descriptors[i] += norm;
        			else
            				_Descriptors[i] += 2. * norm;
    			}
		}
		if( nbN == 0 ) _Descriptors[i] = 0;
		else _Descriptors[i] /= nbN;
		if( _Descriptors[i] > 1. || _Descriptors[i] < -1. ) _Descriptors[i] = 1.;
		if( _Descriptors[i] < 0. ) _Descriptors[i] = -_Descriptors[i];
	}
} // end omp
	delete[] Malpha;
	delete[] Calpha;
	delete[] current_Qlm;
}

void SteinhardtDescriptors::ComputeSteinhardtParameters(string style){
	bool mono = false;
	if( style == "Mono" ) mono = true;
	unsigned int nbAtomType = MySystem->getNbAtomType();
	const unsigned int lmaxi = MyACEBBase->lmax;
	dim = lmaxi; 
	if( _Descriptors ) delete[] _Descriptors;
	_Descriptors = new double[nbDatTot*dim]; // initialize to zero ?
	// search neighbours
	if( !MySystem->getIsNeighbours() || MySystem->get_current_rc() != rc ){
		MySystem->searchNeighbours(rc);
	}
	unsigned int nbNMax = MySystem->getNbMaxN();
  	
	#pragma omp parallel
{
	Array2DLM<ACEComplex> current_Qlm; 
	current_Qlm.init(MyACEBBase->lmax + 1, "A");
        ACEComplex Qlm_total;
	auto sph_harm = MyACEBBase->spherical_harmonics;
	
	double xpos, ypos, zpos, xp, yp, zp, r_norm, ql_squared, norm;
	unsigned int id, nbN;
	long unsigned int indN1, indN2, indN3, ind1, ind2, ind3;
	#pragma omp for schedule(static)
	for(unsigned int i=0;i<nbDatTot;i++){
		current_Qlm.fill({0});
		const Array2DLM<ACEComplex> &ylm = sph_harm.ylm;

		xpos = MySystem->getWrappedPos(i).x;
		ypos = MySystem->getWrappedPos(i).y;
		zpos = MySystem->getWrappedPos(i).z;
		nbN = 0;
		const unsigned int &current_type = MySystem->getAtom(i).type_uint;
		indN1 = (long unsigned int) i * ((long unsigned int) nbNMax + (long unsigned int) 1 );
                indN3 = (long unsigned int) i * (long unsigned int) nbNMax * (long unsigned int) 3 ;
		//ALGORITHM 1: Atomic base A
		for(unsigned int j_loop=0;j_loop<MySystem->getNeighbours(indN1);j_loop++){
                        indN2 = indN1 + (long unsigned int) j_loop + (long unsigned int) 1;
                        id = MySystem->getNeighbours(indN2);
			if( mono && MySystem->getAtom(id).type_uint != current_type ) continue;
			nbN++;
                        ind1 = indN3 + (long unsigned int) j_loop * (long unsigned int) 3;
                        ind2 = ind1 + (long unsigned int) 1;
                        ind3 = ind2 + (long unsigned int) 1;
			// get distance vector
			xp = MySystem->getWrappedPos(id).x+MySystem->getCLNeighbours(ind1)*MySystem->getH1()[0]+MySystem->getCLNeighbours(ind2)*MySystem->getH2()[0]+MySystem->getCLNeighbours(ind3)*MySystem->getH3()[0]-xpos;
			yp = MySystem->getWrappedPos(id).y+MySystem->getCLNeighbours(ind1)*MySystem->getH1()[1]+MySystem->getCLNeighbours(ind2)*MySystem->getH2()[1]+MySystem->getCLNeighbours(ind3)*MySystem->getH3()[1]-ypos;
			zp = MySystem->getWrappedPos(id).z+MySystem->getCLNeighbours(ind1)*MySystem->getH1()[2]+MySystem->getCLNeighbours(ind2)*MySystem->getH2()[2]+MySystem->getCLNeighbours(ind3)*MySystem->getH3()[2]-zpos;

			r_norm = sqrt(xp*xp + yp*yp + zp*zp);
			xp /= r_norm;
			yp /= r_norm;
			zp /= r_norm;
			
			sph_harm.compute_ylm(xp, yp, zp, lmaxi);
			for(unsigned int l=0;l<=lmaxi;l++)
				for(unsigned int m=0;m<=l;m++) current_Qlm(l, m) += ylm(l,m); //accumulation sum over neighbours
			
			
		} //end loop over neighbours
		for(unsigned int l=1;l<=lmaxi;l++){
			ql_squared = 0.;
			for(unsigned int m=0;m<=l;m++){
            			Qlm_total = current_Qlm(l, m);
        			norm = Qlm_total.real * Qlm_total.real + Qlm_total.img  * Qlm_total.img;
        			if(m == 0)
            				ql_squared += norm;
        			else
            				ql_squared += 2. * norm;
    			}
    			ql_squared /= (2.*l + 1.);
    			ql_squared /= (double) nbN * nbN;

    			_Descriptors[i*dim+l-1] = sqrt(ql_squared);
		}
	} // end loop on atoms

} // end omp
}

void SteinhardtDescriptors::ComputeQlm(string mode, string ave_style){
	bool mono = false;
	if( mode == "Mono" ) mono = true;
	bool GenerateNeighMono = false;
	if( ave_style == "Mono" ) GenerateNeighMono = true;
	// search neighbours
	if( !MySystem->getIsNeighbours() || MySystem->get_current_rc() != rc ){
		MySystem->searchNeighbours(rc);
	}
	unsigned int nbNMax = MySystem->getNbMaxN();

	if( Qlm ) delete[] Qlm;
	Qlm = new Array2DLM<ACEComplex>[nbDatTot];
	for(unsigned int i=0;i<nbDatTot;i++){
		Qlm[i].init(MyACEBBase->lmax + 1, "A");
		Qlm[i].fill({0});
	}

	if( GenerateNeighMono ){
		if( NeighMono ) delete[] NeighMono;
		NeighMono = new unsigned int[nbDatTot];
		for(unsigned int i=0;i<nbDatTot;i++) NeighMono[i] = 0;
	}

	#pragma omp parallel
{
        ACEComplex A_total;
	auto sph_harm = MyACEBBase->spherical_harmonics;
	double xpos, ypos, zpos, xp, yp, zp, r_norm;
	unsigned int id;
	long unsigned int indN1, indN2, indN3, ind1, ind2, ind3;
	#pragma omp for schedule(static)
	for(unsigned int i=0;i<nbDatTot;i++){
		const Array2DLM<ACEComplex> &ylm = sph_harm.ylm;
		xpos = MySystem->getWrappedPos(i).x;
		ypos = MySystem->getWrappedPos(i).y;
		zpos = MySystem->getWrappedPos(i).z;
		const unsigned int &current_type = MySystem->getAtom(i).type_uint;
		indN1 = (long unsigned int) i * ((long unsigned int) nbNMax + (long unsigned int) 1 );
                indN3 = (long unsigned int) i * (long unsigned int) nbNMax * (long unsigned int) 3 ;
		//ALGORITHM 1: Atomic base A
		for(unsigned int j_loop=0;j_loop<MySystem->getNeighbours(indN1);j_loop++){
                        indN2 = indN1 + (long unsigned int) j_loop + (long unsigned int) 1;
                        id = MySystem->getNeighbours(indN2);
			if( GenerateNeighMono && MySystem->getAtom(id).type_uint == current_type ) NeighMono[i]++;
			if( mono && MySystem->getAtom(id).type_uint != current_type ) continue;
                        ind1 = indN3 + (long unsigned int) j_loop * (long unsigned int) 3;
                        ind2 = ind1 + (long unsigned int) 1;
                        ind3 = ind2 + (long unsigned int) 1;
			// get distance vector
			xp = MySystem->getWrappedPos(id).x+MySystem->getCLNeighbours(ind1)*MySystem->getH1()[0]+MySystem->getCLNeighbours(ind2)*MySystem->getH2()[0]+MySystem->getCLNeighbours(ind3)*MySystem->getH3()[0]-xpos;
			yp = MySystem->getWrappedPos(id).y+MySystem->getCLNeighbours(ind1)*MySystem->getH1()[1]+MySystem->getCLNeighbours(ind2)*MySystem->getH2()[1]+MySystem->getCLNeighbours(ind3)*MySystem->getH3()[1]-ypos;
			zp = MySystem->getWrappedPos(id).z+MySystem->getCLNeighbours(ind1)*MySystem->getH1()[2]+MySystem->getCLNeighbours(ind2)*MySystem->getH2()[2]+MySystem->getCLNeighbours(ind3)*MySystem->getH3()[2]-zpos;

			r_norm = sqrt(xp*xp + yp*yp + zp*zp);
			xp /= r_norm;
			yp /= r_norm;
			zp /= r_norm;
			
			sph_harm.compute_ylm(xp, yp, zp, l_sph);
			for(unsigned int l=0;l<=l_sph;l++)
				for(unsigned int m=0;m<=l;m++) Qlm[i](l,m) += ylm(l,m); //accumulation sum over neighbours
			
			
		} //end loop over neighbours
	}
} // end omp
}

void SteinhardtDescriptors::AverageSteinhardtMono(){
	const unsigned int lmaxi = MyACEBBase->lmax;
	dim = lmaxi; 
	if( _Descriptors ) delete[] _Descriptors;
	_Descriptors = new double[nbDatTot*dim]; // initialize to zero ?
	if( !Qlm ){
		cerr << "The Qlm array should be computed before computing averaged Steinhardt parameters" << endl;
		exit(EXIT_FAILURE);
	}
	if( !NeighMono ){
		cerr << "The number of neighbours with same type should be computed before avering Steinhardt parameters using Mono mode" << endl;
		exit(EXIT_FAILURE);
	}
	unsigned int nbNMax = MySystem->getNbMaxN();
#pragma omp parallel
{
        ACEComplex A_total;
	Array2DLM<ACEComplex> A_tot_lm;
	A_tot_lm.init(MyACEBBase->lmax + 1, "A");
	double np1, fac2, ql_squared, norm;
	long unsigned int indN1, indN2;
	unsigned int id;
	#pragma omp for schedule(static)
	for(unsigned int i=0;i<nbDatTot;i++){
		indN1 = (long unsigned int) i * ((long unsigned int) nbNMax + (long unsigned int) 1 );
		np1 = (double) NeighMono[i] + 1.;
		fac2 = 1./(np1*np1);
		A_tot_lm.fill({0});
		const unsigned int &current_type = MySystem->getAtom(i).type_uint;
		for(unsigned int l=1;l<=lmaxi;l++){
			for(unsigned int m=0;m<=l;m++){
				A_tot_lm(l,m).img = Qlm[i](l, m).img / (double) NeighMono[i];
				A_tot_lm(l,m).real = Qlm[i](l, m).real / (double) NeighMono[i];
			}
			for(unsigned int j_loop=0;j_loop<MySystem->getNeighbours(indN1);j_loop++){
				indN2 = (long unsigned int) i * ((long unsigned int) nbNMax + (long unsigned int) 1 ) + (long unsigned int) j_loop + (long unsigned int) 1;
				id = MySystem->getNeighbours(indN2);
				if( MySystem->getAtom(id).type_uint != current_type ) continue;
				for(unsigned int m=0;m<=l;m++){
					A_tot_lm(l,m).real += Qlm[id](l, m).real / (double) NeighMono[id];
					A_tot_lm(l,m).img += Qlm[id](l, m).img / (double) NeighMono[id];
				}
			}
			ql_squared = 0.;
			for(unsigned int m=0;m<=l;m++){
            			A_total = A_tot_lm(l, m);
        			norm = A_total.real * A_total.real + A_total.img  * A_total.img;
        			if(m == 0)
            				ql_squared += norm;
        			else
            				ql_squared += 2. * norm;
    			}
    			ql_squared *= fac2;
			ql_squared /= (2.*l + 1.);

    			_Descriptors[i*dim+l-1] = sqrt(ql_squared);
		}
	} // end loop on atoms
} // end omp
}

void SteinhardtDescriptors::AverageSteinhardtMulti(){
	const unsigned int lmaxi = MyACEBBase->lmax;
	dim = lmaxi; 
	if( _Descriptors ) delete[] _Descriptors;
	_Descriptors = new double[nbDatTot*dim]; // initialize to zero ?
	if( !Qlm ){
		cerr << "The Qlm array should be computed before computing averaged Steinhardt parameters" << endl;
		exit(EXIT_FAILURE);
	}
	unsigned int nbNMax = MySystem->getNbMaxN();

#pragma omp parallel
{
        ACEComplex A_total;
	Array2DLM<ACEComplex> A_tot_lm;
	A_tot_lm.init(MyACEBBase->lmax + 1, "A");
	double np1, fac2, ql_squared, norm;
	long unsigned int indN1, indN2, indN3;
	unsigned int id;
	#pragma omp for schedule(static)
	for(unsigned int i=0;i<nbDatTot;i++){
		indN1 = (long unsigned int) i * ((long unsigned int) nbNMax + (long unsigned int) 1 );
		np1 = (double) MySystem->getNeighbours(indN1) + 1.;
		fac2 = 1./(np1*np1);
		A_tot_lm.fill({0});
		for(unsigned int l=1;l<=lmaxi;l++){
			for(unsigned int m=0;m<=l;m++){
				A_tot_lm(l,m).img = Qlm[i](l, m).img / (double) MySystem->getNeighbours(indN1);
				A_tot_lm(l,m).real = Qlm[i](l, m).real / (double) MySystem->getNeighbours(indN1);
			}
			for(unsigned int j_loop=0;j_loop<MySystem->getNeighbours(indN1);j_loop++){
				indN2 = (long unsigned int) i * ((long unsigned int) nbNMax + (long unsigned int) 1 ) + (long unsigned int) j_loop + (long unsigned int) 1;
				id = MySystem->getNeighbours(indN2);
				indN3 = (long unsigned int) id * ((long unsigned int) nbNMax + (long unsigned int) 1 );
				for(unsigned int m=0;m<=l;m++){
					A_tot_lm(l,m).real += Qlm[id](l, m).real / (double) MySystem->getNeighbours(indN3);
					A_tot_lm(l,m).img += Qlm[id](l, m).img / (double) MySystem->getNeighbours(indN3);
				}
			}
			ql_squared = 0.;
			for(unsigned int m=0;m<=l;m++){
            			A_total = A_tot_lm(l, m);
        			norm = A_total.real * A_total.real + A_total.img  * A_total.img;
        			if(m == 0)
            				ql_squared += norm;
        			else
            				ql_squared += 2. * norm;
    			}
    			ql_squared *= fac2;
			ql_squared /= (2.*l + 1.);

    			_Descriptors[i*dim+l-1] = sqrt(ql_squared);
		}
	} // end loop on atoms
} // end omp
}

void SteinhardtDescriptors::setProperties(){
	Properties.push_back("NUMBER_OF_DIMENSION "+to_string(l_sph));
	Properties.push_back("CUTOFF_RADIUS "+to_string(rc));
	Properties.push_back("STEINHARDT_STYLE "+SteinhardtStyle);
	Properties.push_back("AVE_STYLE "+AverageStyle);
	Properties.push_back("STEINHARDT_MODE "+mode);
}

void SteinhardtDescriptors::printDescriptorsPropToDatabase(ofstream &writefile){
	setProperties();
	Descriptors::printDescriptorsPropToDatabase(writefile);
}

void SteinhardtDescriptors::readProperties(vector<string> _Properties){
	Descriptors::readProperties(_Properties);
	readFixedParams(); // read fixed parameters to almost have all values initialized even if _Properties does not contain everything
	size_t pos_rcut, pos_lsph, pos_StStyle, pos_AveStyle, pos_mode;
	string buffer_s, line;
	for(unsigned int s=0;s<_Properties.size();s++){
		pos_mode=_Properties[s].find("STEINHARDT_MODE");
		if( pos_mode!=string::npos ){
			istringstream text(_Properties[s]);
			text >> buffer_s >> mode;
		}
		pos_lsph=_Properties[s].find("NUMBER_OF_DIMENSION");
		if( pos_lsph!=string::npos ){
			istringstream text(_Properties[s]);
			text >> buffer_s >> l_sph;
		}
		pos_rcut=_Properties[s].find("CUTOFF_RADIUS");
		if( pos_rcut!=string::npos ){
			istringstream text(_Properties[s]);
			text >> buffer_s >> rc;
		}
		pos_StStyle=_Properties[s].find("STEINHARDT_STYLE");
		if( pos_StStyle!=string::npos ){
			istringstream text(_Properties[s]);
			text >> buffer_s >> SteinhardtStyle;
		}
		pos_AveStyle=_Properties[s].find("AVE_STYLE");
		if( pos_AveStyle!=string::npos ){
			istringstream text(_Properties[s]);
			text >> buffer_s >> AverageStyle;
		}
	}
}

void SteinhardtDescriptors::readFixedParams(){
	Descriptors::readFixedParams();
	//string fp;
	//#ifdef FIXEDPARAMETERS
	//fp = FIXEDPARAMETERS;
	//#endif
	//string backslash="/";
	//string filename=fp+backslash+FixedParam_Filename;
	//ifstream file(filename, ios::in);
	ifstream file(FixedParam_Filename, ios::in);
	size_t pos_rcut, pos_lsph, pos_StStyle, pos_AveStyle, pos_mode;
	string buffer_s, line;
	if(file){
		while(file){
			getline(file,line);
			pos_mode=line.find("STEINHARDT_DESCRIPTORS_MODE ");
			if(pos_mode!=string::npos){
				istringstream text(line);
				text >> buffer_s >> mode;
			}
			pos_rcut=line.find("STEINHARDT_DESCRIPTORS_RCUT ");
			if(pos_rcut!=string::npos){
				istringstream text(line);
				text >> buffer_s >> rc;
			}
			pos_lsph=line.find("STEINHARDT_DESCRIPTORS_L_SPH ");
			if(pos_lsph!=string::npos){
				istringstream text(line);
				text >> buffer_s >> l_sph;
			}
			pos_StStyle=line.find("STEINHARDT_DESCRIPTORS_STYLE ");
			if(pos_StStyle!=string::npos){
				istringstream text(line);
				text >> buffer_s >> SteinhardtStyle;
			}
			pos_AveStyle=line.find("STEINHARDT_DESCRIPTORS_AVERAGE_STYLE ");
			if(pos_AveStyle!=string::npos){
				istringstream text(line);
				text >> buffer_s >> AverageStyle;
			}
		}
		file.close();
	}
	//else{
	//	cerr << "Can't read /data/FixedParameters/Fixed_Parameters.dat file !" << endl;
	//	exit(EXIT_FAILURE);
	//}
	//cout << "From /data/FixedParameters/FixedParameters.dat we will compute Steinhardt descriptors using cutoff radius of " << rc << " and degree " << l_sph << " with style \"" << SteinhardtStyle << "\" and average style \"" << AverageStyle << "\"" << endl;
}


SteinhardtDescriptors::~SteinhardtDescriptors(){
	delete MyACEBBase;
	if( Qlm ) delete[] Qlm;
	if( NeighMono ) delete[] NeighMono;
}
