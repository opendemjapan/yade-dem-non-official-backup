/*  (c) 2019  Deepak Kunhappan  deepak.kn1990@gmail.com, deepak.kunhappan@3sr-grenoble.fr */
//OceanFOAM2024
#include "FoamYade.H"
#include "PstreamGlobals.H"
#include <mpi.h>
#include <cmath>
#include <string>

void Foam::FoamYade::setRhoP(scalar _rhoP)
{
	rhoP = _rhoP;
}

// void Foam::FoamYade::setScalar1Properties(scalar _rhoP, volScalarField _rho, volScalarField _nu){
// 	rhoP = _rhoP; rho = _rho; nu = _nu;
// }

void Foam::FoamYade::printMsg(const std::string& msg){
	std::cout << " Rank : " << worldRank << "  " << msg << std::endl;
}


void Foam::FoamYade::InitializeCoupling(){
	if (!couplingIsInitialized)
	{
		std::cout << "FOAM: Starting intialization " << std::endl;
		// get local rank and size

		MPI_Comm_rank(PstreamGlobals::MPICommunicators_[0], &localRank);
		MPI_Comm_size(PstreamGlobals::MPICommunicators_[0], &localCommSize);

		/// Get the parent communicator..
		MPI_Comm_get_parent(&parentComm);
		std::cout << "FOAM: Parent communicator set." << std::endl;
		MPI_Intercomm_merge(parentComm, 1, &interComm);
		std::cout << "FOAM: intracommunicator has been made" << std::endl;
		// world comm (intra communicator size) // or just get the remote size?
		MPI_Comm_size(interComm, &worldCommSize);



		// diff in comm size
		commSzDff = abs(worldCommSize - localCommSize);
		couplingIsInitialized = true;

		if (commSzDff == 1) {serialYade = true; }

		mshTree.build_tree();  // build tree.

		if (!serialYade){
			// alloc vector of yadeProcs, yade Master does not have participate in communications.
			yadeProcs.resize(commSzDff-1);
			// we do not receive from yade Master,
			for (unsigned int i=0; i != yadeProcs.size(); ++i) {
				yadeProcs[i].yRank = (int)i+1;
				yadeProcs[i].numParticlesProc.resize(localCommSize);
				std::fill(yadeProcs[i].numParticlesProc.begin(), yadeProcs[i].numParticlesProc.end(), -1);
			}
		}
		else {
			yadeProcs.resize(1);
			yadeProcs[0].yRank = 0;
			yadeProcs[0].numParticlesProc.resize(localCommSize);
			std::fill(yadeProcs[0].numParticlesProc.begin(), yadeProcs[0].numParticlesProc.end(), -1);
		}
		sendMeshBbox();
		initFields();

		// Maximum size for the solver name buffer
		int boolReceived;
    const int maxSize = 16; // Adjust based on expected maximum length
    char openfoamSolverName[maxSize];

    // Receive solver name
    MPI_Status status;
    MPI_Recv(openfoamSolverName, maxSize, MPI_CHAR, 0, TAG_OF_CHART, interComm, &status);
		MPI_Recv(&boolReceived, 1, MPI_INT, 0, TAG_BOOL_GAUSS, interComm, &status);
    solverName = std::string(openfoamSolverName);
		isGaussianInterp = (boolReceived != 0);
		std::cout << "Received isGaussianInterp: " <<  isGaussianInterp << std::endl;
    std::cout << "Received OpenFOAM solver name: " << solverName << std::endl;
		//

		}
}

void Foam::FoamYade::initFields(){

	forAll(uSource,cellI){
		uSource[cellI] = vector(0.0,0.0,0.0);
		if (isGaussianInterp){
			uParticle[cellI] = vector(0.0,0.0,0.0);
			pFraction[cellI] = 1.0;
			pFraction[cellI] = 1.0;

			uSourceDrag[cellI] =0.0;
			uCoeff[cellI] = 0.0;
			uInterp[cellI] = vector(0.0,0.0,0.0);
		}

	}
	pFraction = 1.0;
	pFraction = 1.0;
	interpRange = 1.5*std::pow(mesh.V()[0], 1.0/3.0);
	//sigmaInterp = interpRange*0.42460; // interp_range/(2sqrt(2ln(2))) filter width half maximum;
	//interpRangeCu = std::pow(interpRange, 3.0);
	sigmaPi = 1.0/(std::pow(2*M_PI*interpRange*interpRange, 1.5));
	sigma = interpRange / std::sqrt(2 * std::abs(std::log(0.01)));
}


void Foam::FoamYade::sendMeshBbox(){
	//send mesh bbox from point field, min
	if (!couplingIsInitialized) {std::cerr << " Coupling has not been intialized. " << std::endl; return; }
	// get the mesh pointfield (cell vertices),

	point minBound(1e+50, 1e+50, 1e+50);
	point maxBound(-1e+50, -1e+50, -1e+50);


	for (const auto& pt : mesh.points()){
		minBound.x() = Foam::min(pt.x(), minBound.x());
		minBound.y() = Foam::min(pt.y(), minBound.y());
		minBound.z() = Foam::min(pt.z(), minBound.z());

		maxBound.x() = Foam::max(pt.x(), maxBound.x());
		maxBound.y() = Foam::max(pt.y(), maxBound.y());
		maxBound.z() = Foam::max(pt.z(), maxBound.z());
	}

	std::vector<double> meshBbox = {minBound.x(), minBound.y(), minBound.z(), maxBound.x(), maxBound.y(), maxBound.z()};

	// send bounding box to every yade proc including yade Master.
	for  (int rnk=0; rnk != commSzDff; ++rnk){
		MPI_Request req;
		MPI_Isend(&meshBbox.front(), 6, MPI_DOUBLE, rnk, TAG_GRID_BBOX, interComm, &req);
		reqVec.push_back(req);
	}

	for (auto rq : reqVec){
		MPI_Status status;
		MPI_Wait(&rq, &status);
	}

	reqVec.clear();
}


void Foam::FoamYade::recvYadeIntrs(){


// 	for (int rnk = 0; rnk != commSzDff-1; ++rnk){
// 		MPI_Status status;
// 		MPI_Recv(&yadeProcs[rnk].numParticlesProc.front(), localCommSize, MPI_INT, rnk+1, TAG_SZ_BUFF, interComm, &status);
// 	}

	for (auto& yProc : yadeProcs){
		MPI_Status status;
		MPI_Recv(&yProc.numParticlesProc.front(), localCommSize, MPI_INT, yProc.yRank, TAG_SZ_BUFF, interComm, &status);
	}

	// those yade procs intersecting current grid.
	for (auto& yProc : yadeProcs) {
		if (yProc.numParticlesProc[localRank] > 0 ){
			yProc.numParticles = yProc.numParticlesProc[localRank];
			if (!fibreCpl) {
				yProc.particleDataBuff.resize(yProc.numParticles*10);
			}
			else {
				yProc.particleDataBuff.resize(yProc.numParticles*15);
			}

			yProc.foundBuff.resize(yProc.numParticles); // allocate 'foundbuff' for mesh search result,
			yProc.hydroForceBuff.resize(6*yProc.numParticles);

			std::fill(yProc.foundBuff.begin(),yProc.foundBuff.end(), -1);
			std::fill(yProc.hydroForceBuff.begin(), yProc.hydroForceBuff.end(), 0.0); // init zero force here.
			inCommProcs.push_back(std::make_shared<YadeProc>(yProc));  // keep list of yadeProcs with intersection.
		}
	}


	// get the data from intersecting procs.
	for (auto& yProc : inCommProcs) {
		MPI_Status status;
		std::vector<double>& dBuff = yProc->particleDataBuff;
		MPI_Recv(&dBuff.front(), (int) dBuff.size(), MPI_DOUBLE, yProc->yRank, TAG_YADE_DATA, interComm, &status);
	}

}


// serial case
void Foam::FoamYade::allocArrays(int sz, const std::shared_ptr<YadeProc>& yProc){
	yProc->particleDataBuff.clear(); yProc->hydroForceBuff.clear();
	if (!fibreCpl) {
		yProc->particleDataBuff.resize(sz*10);
	} else {
		yProc->particleDataBuff.resize(sz*15);
	}
	yProc->hydroForceBuff.resize(sz*6);
	yProc->foundBuff.resize(sz);
}



void Foam::FoamYade::locateAllParticles(){
	for (const auto& yProc : inCommProcs){
		for (int np = 0; np != yProc->numParticles; ++np) {
			vector pos(0,0,0);
			if (!fibreCpl){
				pos.x() = yProc->particleDataBuff[np*10];
				pos.y() = yProc->particleDataBuff[np*10+1];
				pos.z() = yProc->particleDataBuff[np*10+2];

			} else {
				pos.x() = yProc->particleDataBuff[np*15];
				pos.y() = yProc->particleDataBuff[np*15+1];
				pos.z() = yProc->particleDataBuff[np*15+2];
			}

			std::vector<int> cellIds = locatePt(pos);

			if (cellIds.size() && cellIds[0] > -1 ){
				std::shared_ptr<YadeParticle> yParticle = std::make_shared<YadeParticle>();
				yProc->inComm = true;
				yParticle->pos = pos;
				yParticle->cellIds = cellIds; yParticle->inCell = cellIds[0];
				yParticle->indx = np; // keep track of 'found particle' index

				yParticle->linearVelocity.x() = yProc->particleDataBuff[np*10+3];
				yParticle->linearVelocity.y() = yProc->particleDataBuff[np*10+4];
				yParticle->linearVelocity.z() = yProc->particleDataBuff[np*10+5];

				yParticle->rotationalVelocity.x() = yProc->particleDataBuff[np*10+6];
				yParticle->rotationalVelocity.y() = yProc->particleDataBuff[np*10+7];
				yParticle->rotationalVelocity.z() = yProc->particleDataBuff[np*10+8];

				yParticle->dia = 2*yProc->particleDataBuff[np*10+9];
				yParticle->calcPartVol();
				yParticle->indx = np;

				yProc->foundBuff[np] = 1;

				yProc->foundParticles.push_back(yParticle);
			}
		}
		yProc->particleDataBuff.clear();
	}

	// send the 'foundBuff' of intersecting procs to Yade.
	for (const auto& yProc : inCommProcs) {
		std::vector<int>& fBuff = yProc->foundBuff;
		int sz =  int (fBuff.size());
		MPI_Send(&fBuff.front(), sz, MPI_INT, yProc->yRank, TAG_SEARCH_RES, interComm);
	}

	//recv info of 'shared particles'.
	std::vector<int> sharedCount; std::vector<int> rnks;
	sharedCount.resize(inCommProcs.size());

	int n = 0;
	for (const auto& yProc : inCommProcs) {
		int& ncount  = sharedCount[n];
		MPI_Status stat;
		MPI_Recv(&ncount, 1, MPI_INT, yProc->yRank, TAG_SHARED_ID, interComm, &stat);
		if (ncount > 0)  rnks.push_back(n);
		++n;
	}


	 std::vector<std::vector<std::vector<int>>> sharedBuff; sharedBuff.resize(inCommProcs.size());
	// prealloc some arrays in sharedBuff;
	for (unsigned i =0; i != sharedCount.size(); ++i) {
		if (sharedCount[i] > 0) sharedBuff[i].resize(sharedCount[i]);
	}



	if (rnks.size()) {

		for (unsigned i = 0; i != rnks.size();  ++i) {
			const int& sender  = inCommProcs[rnks[i]]->yRank;
			const int& ncount  = sharedCount[rnks[i]];
			if (ncount == 0) continue;
			for (int ii =0; ii != ncount; ++ ii) {
				std::vector<int> buff;
				MPI_Status status;
				MPI_Probe(sender, TAG_SHARED_ID, interComm, &status);
				int sz;
				MPI_Get_count(&status, MPI_INT, &sz);
				buff.resize(sz);
				MPI_Recv(&buff.front(), sz, MPI_INT, sender, TAG_SHARED_ID, interComm, &status);
				sharedBuff[rnks[i]][ii] = buff;
			}
		}
// 		// keep indexes of 'shared particle' from each yade proc.
// 		for (unsigned i =0; i != rnks.size(); ++i) {
// 			const std::shared_ptr<YadeProc>& yPrc = inCommProcs[rnks[i]];
// 			const int& ncount = sharedCount[rnks[i]];
// 			for (int ii=0; ii != ncount; ++ii) {
// 				const auto& buff = sharedBuff[rnks[i]][ii];
// 				const int& pIndx = buff[0];
// 				const int& shardIndx = getpIndx(yPrc->foundParticles, pIndx);
// 				if (shardIndx >=  0 ) {
// 					yPrc->foundParticles[shardIndx]->sharedParticle = true ;
// 					yPrc->foundParticles[shardIndx]->commRanks.resize(buff.size()-1);
// 					std::copy(buff.begin()+1, buff.end(), yPrc->foundParticles[shardIndx]->commRanks.begin());
// 					yPrc->sharedPindxs.push_back(shardIndx);
// 				}
//
//
// 			}
// 		}
//
// // 		//define 'owner' for the shared particles.
// 		for (const auto& yProc : inCommProcs) {
// 			for (const auto& inx  : yProc->sharedPindxs) {
// 				const auto& prt = yProc->foundParticles[inx];
// 				int numCells = prt->cellIds.size();
// 				std::vector<int> otherCellSz; otherCellSz.resize(prt->commRanks.size());
// 				// send and recv the sizes of cellids from each proc. The proc having the largest sz of cellids is the  particle owner.
// 				// first send..
// 				std::vector<MPI_Request> reqs;
//
// 				for (const auto& rnk : prt->commRanks){
// 					MPI_Request req;
// 					MPI_Isend(&numCells, 1, MPI_INT, rnk, TAG_ID, interComm, &req);
// 					reqs.push_back(req);
// 				}
// 				// recv .
// 				int n = 0;
// 				for (const auto& rnk : prt->commRanks) {
// 					MPI_Status stat;
// 					MPI_Recv(&otherCellSz[n], 1, MPI_INT, rnk, TAG_ID, interComm, &stat);
// 					++n;
// 				}
//
// 				// complete MPI_Isend
// 				for (auto& req : reqs) {
// 					MPI_Status stat;
// 					MPI_Wait(&req, &stat);
// 				}
//
// 			}
// 		}
//
	}
}

std::vector<int> Foam::FoamYade::locatePt(const vector& pt){
	if (!isGaussianInterp) {
		std::vector<int> cellId;
		int inCell = mesh.findCell(pt);
		if (inCell > -1) cellId.push_back(inCell);
		return cellId;
	}
	else {
		return mshTree.nnearestCellsRange(pt, interpRange, true); }
}




void Foam::FoamYade::buildCellPartList(YadeProc* yProc) {
//  build contribution from particles to the grid from a given yade Proc.
	if (! yProc->foundParticles.size() ) { return; }

	if (isGaussianInterp) {

		calcInterpWeightGaussianNormal(yProc->foundParticles);
		for (auto& prt : yProc->foundParticles) {


			for (unsigned int i =0 ; i != prt->interpCellWeightNormal.size(); ++i){
				const label& cellId = prt->interpCellWeightNormal[i].first;
				const double& weight = prt->interpCellWeightNormal[i].second;
				setPvolContrib(cellId, prt->vol*weight, prt->linearVelocity*prt->vol*weight,weight);
				// setPvolContrib(cellId, prt->vol, prt->linearVelocity*prt->vol,weight);
			}
		}
	}
	else{

		for (auto& prt : yProc->foundParticles) {
				if (mesh.findCell(prt->pos) == prt->inCell){
					setPvolContrib(prt->inCell, prt->vol, prt->linearVelocity*prt->vol,1);
				}
		}

	}
}


void Foam::FoamYade::buildWeightPartList(YadeProc* yProc) {
//  build contribution from particles to the grid from a given yade Proc.
	if (! yProc->foundParticles.size() ) { return; }

	if (isGaussianInterp) {
		calcInterpWeightGaussian(yProc->foundParticles);
		for (auto& prt : yProc->foundParticles) {
			double  weigthValue=0;


			for (unsigned int i =0 ; i != prt->interpCellWeight.size(); ++i){
				const label& cellId = prt->interpCellWeight[i].first;
				const double& weight = prt->interpCellWeight[i].second;
				weigthValue += weight;
			}
			setWeightContr(prt->indx, weigthValue);
		}
	}
}


void Foam::FoamYade::setPvolContrib(const int& cellId, const double& pVol, const vector& pVel, const double& weight) {
	// if empty insert contribution,
	if (! pVolcontrib.size() ) {
	  	pVolcontrib.insert({cellId, std::make_tuple(pVol, pVel, weight)});  // Changed from pair to tuple
			cellCount.push_back(std::make_pair(cellId, 1));
			return;
	}
	std::map<int, std::tuple<double, vector,double> >::iterator it = pVolcontrib.find(cellId);
	if ( it == pVolcontrib.end()) {
		pVolcontrib.insert({cellId, std::make_tuple(pVol, pVel, weight)});  // Changed from pair to tuple
		cellCount.push_back(std::make_pair(cellId,1));
	} else {

		std::get<0>(it->second) += pVol;                // Add volume
		std::get<1>(it->second) += pVel;                // Add velocity
		std::get<2>(it->second) += weight;              // Add weight
		incrementCellCount(cellId);

	}
}


void Foam::FoamYade::setWeightContr(const int& index, const double& weight) {
	// if empty insert contribution,
	if (! setWeight.size() ) {
			setWeight.insert({index, weight});
			return;
	}

	std::map<int, double>::iterator it = setWeight.find(index);
	if ( it == setWeight.end()) {
		setWeight.insert({index, weight});
	} else {

		// it->first += pVol;
		it->second += weight;
		// incrementCellCount(cellId);

	}
}



void Foam::FoamYade::incrementCellCount(const int& cellId) {
	for (auto& cellC : cellCount) {
		if (cellC.first == cellId) {cellC.second += 1;}
	}
}

//
// void Foam::FoamYade::setCellVolFraction(){
// 	// set the fluid vol fraction and particle velocity to the grid;
// 	if (!pVolcontrib.size()) {return; }
// 	for (const auto& iv : pVolcontrib) {
// 		const int& cellId = iv.first;
// 		const double& pVol = iv.second.first/mesh.V()[cellId];
// 		const vector& pVel = iv.second.second/mesh.V()[cellId];
// 		const double& vfrc = 1.0 - pVol;
// 		pFraction[cellId] = (vfrc > 0.10 && vfrc < 1.0 ) ? vfrc : 0.10;
// 		uParticle[cellId] = pVel/(1.0 - pFraction[cellId]);
//
// 	}
// }




void Foam::FoamYade::setCellVolFraction(){
	// set the fluid vol fraction and particle velocity to the grid;


	if (!pVolcontrib.size()) {return; }
	for (const auto& iv : pVolcontrib) {
		const int& cellId = iv.first;
		const double& pVol = std::get<0>(iv.second) / mesh.V()[cellId];  // Access volume
		const vector& pVel = std::get<1>(iv.second) / mesh.V()[cellId];  // Access velocity
		const double& weight = std::get<2>(iv.second);  // Access weight
		const double& vfrc = 1.0 - pVol;
		pFraction[cellId] = (vfrc > 0.10 && vfrc < 1.0 ) ? vfrc : 0.10;
		uParticle[cellId] = pVel;
		// uParticle[cellId] = pVel/(1.0 - pFraction[cellId]);

	}


}



void Foam::FoamYade::collectWeights() {


		std::map<int, double> localSetWeight;
    for (const auto& ip : setWeight) {
        const int& index = ip.first;
        const double& weightPrt = ip.second;
        localSetWeight[index] += weightPrt;
    }

    std::map<int, double> globalSetWeight;  // This will store averaged setWeights
		// std::map<int, double> globalParticleTotalSetWeight;

		if (localRank == 0) {
				// Receive weights from all ranks
				for (int rank = 0; rank < localCommSize; ++rank) {
						if (rank != 0) {
								int recvSize = 0;
								MPI_Recv(&recvSize, 1, MPI_INT, rank, 0, PstreamGlobals::MPICommunicators_[0], MPI_STATUS_IGNORE);

								std::vector<std::pair<int, double>> recvData(recvSize);
								MPI_Recv(recvData.data(), recvSize * sizeof(std::pair<int, double>), MPI_BYTE, rank, 0, PstreamGlobals::MPICommunicators_[0], MPI_STATUS_IGNORE);

								for (const auto& [index, weightPrt] : recvData) {
										globalSetWeight[index] += weightPrt;
								}
						} else {
								for (const auto& [index, weightPrt] : localSetWeight) {
										globalSetWeight[index] += weightPrt;
								}
						}
				}
		} else {
				// Send local weights to rank 0
				int sendSize = localSetWeight.size();
				std::vector<std::pair<int, double>> sendData(localSetWeight.begin(), localSetWeight.end());
				MPI_Send(&sendSize, 1, MPI_INT, 0, 0, PstreamGlobals::MPICommunicators_[0]);
				MPI_Send(sendData.data(), sendSize * sizeof(std::pair<int, double>), MPI_BYTE, 0, 0, PstreamGlobals::MPICommunicators_[0]);
		}

		// Broadcast global weights to all ranks
		if (localRank == 0) {
				int broadcastSize = globalSetWeight.size();
				std::vector<std::pair<int, double>> broadcastData(globalSetWeight.begin(), globalSetWeight.end());

				MPI_Bcast(&broadcastSize, 1, MPI_INT, 0, PstreamGlobals::MPICommunicators_[0]);
				MPI_Bcast(broadcastData.data(), broadcastSize * sizeof(std::pair<int, double>), MPI_BYTE, 0, PstreamGlobals::MPICommunicators_[0]);
		} else {
				int broadcastSize = 0;
				MPI_Bcast(&broadcastSize, 1, MPI_INT, 0, PstreamGlobals::MPICommunicators_[0]);

				std::vector<std::pair<int, double>> broadcastData(broadcastSize);
				MPI_Bcast(broadcastData.data(), broadcastSize * sizeof(std::pair<int, double>), MPI_BYTE, 0, PstreamGlobals::MPICommunicators_[0]);

				for (const auto& [index, weightPrt] : broadcastData) {
						globalSetWeight[index] = weightPrt;
				}
		}

		double totalSetWeight = 0.0;
		for (const auto& [index, weightPrt] : globalSetWeight) {
			  globalParticleTotalSetWeight[index] = weightPrt; // Store totalSetWeight for each particle
				totalSetWeight += weightPrt;
		}
}



//
// void Foam::FoamYade::setCellVolFraction() {
//
// 	if (isGaussianInterp) {
//
//     // MPI_Barrier(PstreamGlobals::MPICommunicators_[0]);
//     // std::cout << "localRank: " << localRank << std::endl;
//
//     // Step 1: Calculate local total weight for each cell
//     std::map<int, double> localTotalWeight;
//     for (const auto& iv : pVolcontrib) {
//         const int& cellId = iv.first;
//         const double& weight = std::get<2>(iv.second);
//         localTotalWeight[cellId] += weight;
//         // std::cout << "Rank " << localRank << " - Cell " << cellId << ", Local Weight: " << weight << std::endl;
// 				// std::cout << "localTotalWeight size " << localTotalWeight.size()<< std::endl;
//
//     }
//
//     // Step 2: Gather all local weights on rank 0
//     std::map<int, double> globalTotalWeight;
//     if (localRank == 0) {
//         // Receive weights from all ranks
//         for (int rank = 0; rank < localCommSize; ++rank) {
//             if (rank != 0) {
//                 int recvSize = 0;
//                 MPI_Recv(&recvSize, 1, MPI_INT, rank, 0, PstreamGlobals::MPICommunicators_[0], MPI_STATUS_IGNORE);
//
//                 std::vector<std::pair<int, double>> recvData(recvSize);
//                 MPI_Recv(recvData.data(), recvSize * sizeof(std::pair<int, double>), MPI_BYTE, rank, 0, PstreamGlobals::MPICommunicators_[0], MPI_STATUS_IGNORE);
//
//                 for (const auto& [cellId, weight] : recvData) {
//                     globalTotalWeight[cellId] += weight;
//                 }
//             } else {
//                 for (const auto& [cellId, weight] : localTotalWeight) {
//                     globalTotalWeight[cellId] += weight;
//                 }
//             }
//         }
//     } else {
//         // Send local weights to rank 0
//         int sendSize = localTotalWeight.size();
//         std::vector<std::pair<int, double>> sendData(localTotalWeight.begin(), localTotalWeight.end());
//         MPI_Send(&sendSize, 1, MPI_INT, 0, 0, PstreamGlobals::MPICommunicators_[0]);
//         MPI_Send(sendData.data(), sendSize * sizeof(std::pair<int, double>), MPI_BYTE, 0, 0, PstreamGlobals::MPICommunicators_[0]);
//     }
//
//     // Step 3: Broadcast global weights to all ranks
//     if (localRank == 0) {
//         int broadcastSize = globalTotalWeight.size();
//         std::vector<std::pair<int, double>> broadcastData(globalTotalWeight.begin(), globalTotalWeight.end());
//
//         MPI_Bcast(&broadcastSize, 1, MPI_INT, 0, PstreamGlobals::MPICommunicators_[0]);
//         MPI_Bcast(broadcastData.data(), broadcastSize * sizeof(std::pair<int, double>), MPI_BYTE, 0, PstreamGlobals::MPICommunicators_[0]);
//     } else {
//         int broadcastSize = 0;
//         MPI_Bcast(&broadcastSize, 1, MPI_INT, 0, PstreamGlobals::MPICommunicators_[0]);
//
//         std::vector<std::pair<int, double>> broadcastData(broadcastSize);
//         MPI_Bcast(broadcastData.data(), broadcastSize * sizeof(std::pair<int, double>), MPI_BYTE, 0, PstreamGlobals::MPICommunicators_[0]);
//
//         for (const auto& [cellId, weight] : broadcastData) {
//             globalTotalWeight[cellId] = weight;
//         }
//     }
// 		// std::cout << "globalTotalWeight size " << globalTotalWeight.size()<< std::endl;
// 		//
// 		// for (const auto& [cellId, weight] : globalTotalWeight) {
// 		//     std::cout << "Rank " << localRank << " - Cell " << cellId << ", Final Weight: " << weight << std::endl;
// 		// }
//
// 		double totalGlobalWeight = 0.0;
// 		for (const auto& [cellId, weight] : globalTotalWeight) {
// 		    totalGlobalWeight += weight;
// 		}
//
// 		// std::cout << "Total sum of globalTotalWeight: " << totalGlobalWeight << std::endl;
//
//
//     // Step 4: Normalize the weights based on global totals
//     for (const auto& iv : pVolcontrib) {
//
//         const int& cellId = iv.first;
//         const double& pVol = std::get<0>(iv.second) / mesh.V()[cellId];
//         const vector& pVel = std::get<1>(iv.second) / mesh.V()[cellId];
//         const double& weight = std::get<2>(iv.second);
//
// 				double normalizedWeight = weight;
// 				normalizedWeight /= totalGlobalWeight;
// 				// std::cout << "a Rank " << localRank << " - Cell " << cellId << ", globalTotalWeight[cellId];: " << globalTotalWeight[cellId] << ", normalizedWeight: " << normalizedWeight<< std::endl;
//
//         const double& vfrc = 1.0 - pVol/normalizedWeight;
//         pFraction[cellId] = (vfrc > 0.10 && vfrc < 1.0) ? vfrc : 0.10;
//         normalizedW[cellId] = normalizedWeight;
//         uParticle[cellId] = pVel/normalizedWeight / (1.0 - pFraction[cellId]);
//         // uParticle[cellId] = pVel*normalizedWeight;
// 				std::cout << "pFraction[cellId] = " << 	pFraction[cellId]   <<",cellId = " << cellId   << "normalizedW[cellId] = " << 	normalizedW[cellId]   << std::endl;
//
//     }
//
//
// 			//
// 			// for (const auto& iv : pVolcontrib) {
// 			// 	const int& cellId = iv.first;
// 			// 	const double& pVol = std::get<0>(iv.second) / mesh.V()[cellId];  // Access volume
// 			// 	const vector& pVel = std::get<1>(iv.second) / mesh.V()[cellId];  // Access velocity
// 			// 	const double& weight = std::get<2>(iv.second);  // Access weight
// 			// 	const double& vfrc = 1.0 - pVol;
// 			// 	pFraction[cellId] = (vfrc > 0.10 && vfrc < 1.0 ) ? vfrc : 0.10;
// 			// 	std::cout  <<",cellId = " << cellId  <<", weight = " << weight  << std::endl;
// 			// 	// std::cout << "pFraction[cellId] = " << 	pFraction[cellId]   <<",cellId = " << cellId   << std::endl;
// 			// 	// std::cout << "iv.second.first = " << iv.second.first <<", mesh.V()[cellId] = " << mesh.V()[cellId]   << std::endl;
// 			//
// 			// 	uParticle[cellId] = pVel/(1.0 - pFraction[cellId]);
// 			//
// 			// }
//
//
// 	}
// 	else{
// 			if (!pVolcontrib.size()) {return; }
// 			for (const auto& iv : pVolcontrib) {
// 				const int& cellId = iv.first;
// 				const double& pVol = std::get<0>(iv.second) / mesh.V()[cellId];  // Access volume
// 				const vector& pVel = std::get<1>(iv.second) / mesh.V()[cellId];  // Access velocity
// 				const double& weight = std::get<2>(iv.second);  // Access weight
// 				const double& vfrc = 1.0 - pVol;
// 				pFraction[cellId] = (vfrc > 0.10 && vfrc < 1.0 ) ? vfrc : 0.10;
// 				std::cout  <<",cellId = " << cellId  <<", weight = " << weight  << std::endl;
// 				// std::cout << "pFraction[cellId] = " << 	pFraction[cellId]   <<",cellId = " << cellId   << std::endl;
// 				// std::cout << "iv.second.first = " << iv.second.first <<", mesh.V()[cellId] = " << mesh.V()[cellId]   << std::endl;
//
// 				uParticle[cellId] = pVel/(1.0 - pFraction[cellId]);
//
// 			}
// 	}
//
// }
//
//
//



void Foam::FoamYade::calcInterpWeightGaussian(std::vector<std::shared_ptr<YadeParticle> >& yParticles ){

	// get a list of particles and calculate the gaussian weight
	if (! yParticles.size()) {return; }
	for (auto & prt : yParticles ){

		prt->interpCellWeight.clear();
		if (! prt->cellIds.size()) {return;  }
		double allwt = 0.0;
		for (unsigned  i = 0; i !=  prt->cellIds.size(); ++ i){
			double distsq = 0.0;
			const double& ds1 = mesh.C()[prt->cellIds[i]].x() - prt-> pos.x();
			const double& ds2 = mesh.C()[prt->cellIds[i]].y() - prt-> pos.y();
			const double& ds3 = mesh.C()[prt->cellIds[i]].z() - prt-> pos.z();
			distsq = (ds1*ds1)+ (ds2*ds2) + (ds3*ds3);
			double weight = exp(-distsq/(2*std::pow(sigma, 2)));
			allwt += weight;

			prt -> interpCellWeight.push_back(std::make_pair(prt->cellIds[i], weight));
		}
		// for (auto& it : prt->interpCellWeight){
		// 	it.second = it.second/allwt;
		// }
	}
}


void Foam::FoamYade::calcInterpWeightGaussianNormal(std::vector<std::shared_ptr<YadeParticle> >& yParticles ){

	// get a list of particles and calculate the gaussian weight
	if (! yParticles.size()) {return; }
	for (auto & prt : yParticles ){

		prt->interpCellWeightNormal.clear();
		if (! prt->cellIds.size()) {return;  }

		int particleIndex = prt->indx;  // Replace `index` with the correct member for particle ID if different
		// Check if a totalSetWeight is available for this particle
		auto it = globalParticleTotalSetWeight.find(particleIndex);
		double totalSetWeight = it->second;

		double allwt = 0.0;
		for (unsigned  i = 0; i !=  prt->cellIds.size(); ++ i){
			double distsq = 0.0;
			const double& ds1 = mesh.C()[prt->cellIds[i]].x() - prt-> pos.x();
			const double& ds2 = mesh.C()[prt->cellIds[i]].y() - prt-> pos.y();
			const double& ds3 = mesh.C()[prt->cellIds[i]].z() - prt-> pos.z();
			distsq = (ds1*ds1)+ (ds2*ds2) + (ds3*ds3);
			double weight = exp(-distsq/(2*std::pow(sigma, 2)));
			allwt += weight;



			prt -> interpCellWeightNormal.push_back(std::make_pair(prt->cellIds[i], weight/totalSetWeight));
		}
		// for (auto& it : prt->interpCellWeight){
		// 	it.second = it.second/allwt;
		// }
	}
}


void Foam::FoamYade::calcHydroForce(YadeProc* yProc){
	// calculate hydrodyamic forces, source terms from each yade proc.

	if (!yProc->foundParticles.size()) {return; }
	for (const auto & prt : yProc->foundParticles){
		initParticleForce(prt.get());
		if (solverName=="icoFoamYade"){
			stokesDragForce(prt.get());
			// analyzeForces(prt.get());

		} else {
			// hydroDragForceNoGauss(prt.get());
			// archimedesForceNoGauss(prt.get());

			hydroDragForce(prt.get());
			archimedesForce(prt.get());
			// addedMassForce(prt.get());
			// analyzeForces(prt.get());

		}

	}
}


/* Forces */

void Foam::FoamYade::initParticleForce(YadeParticle* prt){
	prt->hydroForce = vector(0,0,0);
	prt->hydroTorque = vector(0,0,0);
}



void Foam::FoamYade::hydroDragForce(YadeParticle*  prt){

	if (isGaussianInterp) {

	if (!prt->interpCellWeightNormal.size()){return; }
	vector uf(0,0,0);
	double pFraction_p = 0.0;
	double pv = 0.0;
	int count = 0;

	for (const auto& idwt : prt->interpCellWeightNormal){
		const double& wt = idwt.second;
		// const double& wt = normalizedW[idwt.first];

		uf += (U[idwt.first]*wt);
		// pFraction_f += (pFraction[idwt.first])*wt;
		pFraction_p += (1-pFraction[idwt.first]);

		pv += (prt->vol)*wt;
		count +=1;
	}
	 double pFraction_f = 1-pFraction_p;
	// std::cout << "pFraction_f: " << pFraction_f<< std::endl;
	// std::cout << "pFraction_p: " << pFraction_p<< std::endl;

	// pFraction_f /=count;
	// double pFraction_p = 1-pFraction_f;

	const vector urelvel = (uf-prt->linearVelocity);
	const double magUR = mag(urelvel);
	const double Re =  ((magUR*prt->dia)/nu[prt->inCell]);
	double cd = 0;
	if (Re > small) cd = Re < 1000 ? (24/(Re))*(1+(0.15*std::pow(Re, 0.687))) : 0.44;
	double coeff;

	if (pFraction_f > 0.8){
		coeff = 0.75*cd*pFraction_f*pFraction_p*(1/prt->dia)*rho[prt->inCell]*magUR*std::pow(pFraction_f, -2.65);
	} else {
		const double& mu_f = nu[prt->inCell]*rho[prt->inCell];
		const double& pFraction_pSq = std::pow(pFraction_p, 2);
		const double& dpSq = std::pow(prt->dia, 2);
		double cf1 = 150*mu_f*(pFraction_pSq)*(1/(pFraction_f*dpSq));
		double cf2 = 1.75*pFraction_p*rho[prt->inCell]*(1/(prt->dia*pFraction_f))*magUR;
		coeff = cf1+cf2;
	}


	vector hf = pv*coeff*urelvel*(1.0/pFraction_p);

	prt->hydroForce += hf;
	// prt->hydroDragForce = hf;
	// std::cout << "localRank: " << localRank << ",  prt->indx : " << prt->indx <<",  prt->inCell : " << prt->inCell << ", hf " << hf.y() << std::endl;

	for (const auto& idwt : prt->interpCellWeightNormal){
		const double& wt = idwt.second;
		// const double& wt = normalizedW[idwt.first];
		double ooCellVol = (prt->vol)/(rho[prt->inCell]*mesh.V()[idwt.first]);
		uInterp[idwt.first] +=  (U[idwt.first]*wt);
		uSourceDrag[idwt.first] += (-coeff*wt*ooCellVol);
	}

}
	else {
			vector uf(0,0,0);
			double pFraction_f =  pFraction[mesh.findCell(prt->pos)];
			double pv =  prt->vol;
			uf = U[prt->inCell];
			double pFraction_p = 1-pFraction_f;

			autoPtr<interpolation<vector> > interpVel = interpolation<vector>::New("cell", U);
			const vector& uFluid = interpVel->interpolate(prt->pos, prt->inCell);
			const vector urelvel = (uFluid-prt->linearVelocity);
			const double magUR = mag(urelvel);
			const double Re =  ((magUR*prt->dia)/nu[prt->inCell]);
			double cd = 0;
			if (Re > small) cd = Re < 1000 ? (24/(Re))*(1+(0.15*std::pow(Re, 0.687))) : 0.44;
			double coeff;

			if (pFraction_f > 0.8){
				coeff = 0.75*cd*pFraction_f*pFraction_p*(1/prt->dia)*rho[prt->inCell]*magUR*std::pow(pFraction_f, -2.65);
			} else {
				const double& mu_f = nu[prt->inCell]*rho[prt->inCell];
				const double& pFraction_pSq = std::pow(pFraction_p, 2);
				const double& dpSq = std::pow(prt->dia, 2);
				double cf1 = 150*mu_f*(pFraction_pSq)*(1/(pFraction_f*dpSq));
				double cf2 = 1.75*pFraction_p*rho[prt->inCell]*(1/(prt->dia*pFraction_f))*magUR;
				coeff = cf1+cf2;
			}

			vector hf = pv*coeff*urelvel*(1.0/pFraction_p);

			prt->hydroForce += hf;
			// prt->hydroDragForce = hf;
			double ooCellVol = (prt->vol)/(rho[prt->inCell]*mesh.V()[prt->inCell]);
			uInterp[prt->inCell] =  U[prt->inCell];
			uSourceDrag[prt->inCell] = -coeff*ooCellVol;

		}


}


void Foam::FoamYade::addedMassForce(YadeParticle* prt){

	vector ddtUf(0,0,0); double pv = 0.0;

	for (unsigned i=0; i != prt->interpCellWeightNormal.size(); ++i) {
		const double& wt = prt->interpCellWeightNormal[i].second;
		const int& id = prt->interpCellWeightNormal[i].first;
		pv += (prt->vol*wt);
		ddtUf = ddtUf + (ddtU[id]*wt);
	}
	pv = pv/prt->interpCellWeightNormal.size();
	const vector& f = pv*(ddtUf - (prt->linearVelocity/deltaT))*rhoP;
	prt -> hydroForce += f;

	for (unsigned int i=0; i != prt->interpCellWeightNormal.size(); ++i) {
		const double& wt = prt->interpCellWeightNormal[i].second;
		const int& id = prt-> interpCellWeightNormal[i].first;
		const double& ooCellVol = 1./(mesh.V()[id]*rho[id]);
		uSource[id] = uSource[id]+ (-f*wt*ooCellVol);
	}

}

void Foam::FoamYade::archimedesForce(YadeParticle* prt) {

	if (isGaussianInterp) {

	vector divt(0,0,0); vector pg(0,0,0); double pv = 0.0;

	for (unsigned i =0 ; i != prt->interpCellWeightNormal.size(); ++i) {
		const int& cellId = prt->interpCellWeightNormal[i].first;
		// const double& wt = normalizedW[cellId];
		const double& wt = prt->interpCellWeightNormal[i].second;

		pv +=  (prt->vol)*wt;
		divt = divt + (2.0*divT[cellId]*wt);
		pg   =  pg + (gradP[cellId]*wt);
		// std::cout << "cellId: " << cellId << ",  wt: " <<wt<< std::endl;

	}

	// const vector& f = pv*(-pg+divt);
	const vector& f = (prt->vol)*(-pg+divt);
	prt->hydroForce += f;
  // prt->archimedesForce = f;
	// std::cout << "localRank: " << localRank << ",  prt->indx : " << prt->indx << ",  pv : " << pv << ", f " << f.y() << std::endl;

	// for (unsigned i = 0; i != prt->interpCellWeightNormal.size(); ++i){
	// 	const int& cellId = prt->interpCellWeightNormal[i].first;
	// 	const double& wt = normalizedW[cellId];
	// 	const double& ooCellVol = 1./(mesh.V()[cellId]*rho);
	// 	uSource[cellId] = uSource[cellId] + (-f*wt*ooCellVol);
	// }
}
else{
		autoPtr<interpolation<vector> > interpGardP = interpolation<vector>::New("cell", gradP);
		const vector& interpGardPress = interpGardP->interpolate(prt->pos, prt->inCell);

		prt->hydroForce += -prt->vol*interpGardPress*rho[prt->inCell];
		// prt->archimedesForce = -prt->vol*interpGardPress*rho;
		const vector& f = -prt->vol*interpGardPress*rho[prt->inCell];

}
}


void Foam::FoamYade::stokesDragForce(YadeParticle* prt) {
	autoPtr<interpolation<vector> > interpVel = interpolation<vector>::New("cell", U);
	const vector& uFluid = interpVel->interpolate(prt->pos, prt->inCell);
	const double& coeff = 3*M_PI*(prt->dia)*nu[prt->inCell]*rho[prt->inCell];
	const double& ooCellVol = 1./(mesh.V()[prt->inCell]*rho[prt->inCell]);
	prt->hydroForce = coeff*(uFluid-prt->linearVelocity);
	uSource[prt->inCell]  += (-1*ooCellVol*prt->hydroForce);

}

void Foam::FoamYade::stokesDragTorque(YadeParticle* prt) {

	autoPtr<interpolation<tensor> > interpGradV = interpolation<tensor>::New("cell", vGrad);
	const tensor& vGradPt = interpGradV->interpolate(prt->pos, prt->inCell);
	scalar s1 = vGradPt.zy() - vGradPt.yz(); scalar s2 = vGradPt.zx() - vGradPt.xz(); scalar s3 = vGradPt.yx() - vGradPt.xy();
	vector wfluid(s1,s2,s3);
	prt->hydroTorque = M_PI*(pow(prt->dia, 3))*(wfluid-prt->rotationalVelocity)*nu[prt->inCell]*rho[prt->inCell];
}


void Foam::FoamYade::updateSources() {

	if (!pVolcontrib.size()) {return; }

	for (const auto& iv : pVolcontrib) {
		const int& cellId = iv.first;
		const double pFractionf = pFraction[cellId]; const double pFractionp = 1-pFraction[cellId];
		uCoeff[cellId] = mag(U[cellId]) > small ? (U[cellId] & uInterp[cellId])/(mag(U[cellId])) : 0.0;
		uSourceDrag[cellId] = uSourceDrag[cellId]/(pFractionp*pFractionf); //similar result?
		// uSourceDrag[cellId] = uSourceDrag[cellId];
		uCoeff[cellId] = uCoeff[cellId]*uSourceDrag[cellId];
	}

}


void Foam::FoamYade::calcHydroTorque(YadeProc* yProc){
	for (auto & prt : yProc->foundParticles) {
		if (isGaussianInterp) {
			scalar s1=0.0; scalar s2=0.0; scalar s3=0.0;
			for (unsigned i =0; i != prt->interpCellWeightNormal.size(); ++i) {
				const int& cellId = prt->interpCellWeightNormal[i].first;
				const double& wt = prt->interpCellWeightNormal[i].second;
				s1 += ((vGrad[cellId].yz() - vGrad[cellId].zy())*wt);
				s2 += ((vGrad[cellId].zx() - vGrad[cellId].xz())*wt);
				s3 += ((vGrad[cellId].yx() - vGrad[cellId].xy())*wt);
				//s3 += (vGrad[cellId].yx() - vGrad[cellId].xy());
			}
			const vector wfluid(s1,s2,s3);
			prt->hydroTorque += M_PI*(pow(prt->dia, 3))*(wfluid-prt->rotationalVelocity)*nu[prt->inCell]*rho[prt->inCell];
		} else {
			stokesDragTorque(prt.get());
		}
	}
}

// void Foam::FoamYade::

void Foam::FoamYade::sendHydroForceYadeMPI(){
	// set forces in hydroForceBuff
	for (auto& yProc : inCommProcs){
		for (auto & prt : yProc->foundParticles){
			//forces
			yProc->hydroForceBuff[6*prt->indx]   = prt->hydroForce.x();
			yProc->hydroForceBuff[6*prt->indx+1] = prt->hydroForce.y();
			yProc->hydroForceBuff[6*prt->indx+2] = prt->hydroForce.z();
			//torquesupdate
			yProc->hydroForceBuff[6*prt->indx+3] = prt->hydroTorque.x();
			yProc->hydroForceBuff[6*prt->indx+4] = prt->hydroTorque.y();
			yProc->hydroForceBuff[6*prt->indx+5] = prt->hydroTorque.z();
		}
	}

	for (auto & yProc : inCommProcs){
		std::vector<double>& fBuff = yProc->hydroForceBuff;
		MPI_Send(&fBuff.front(), int(fBuff.size()), MPI_DOUBLE, yProc->yRank, TAG_FORCE, interComm);
	}

}


void Foam::FoamYade::exchangeDT(){
	if (localRank == 0) {
		MPI_Send(&deltaT, 1, MPI_DOUBLE, 0, TAG_FLUID_DT, interComm);
	}
	if (!serialYade){
		if (localRank == 0) {
			MPI_Status status;
			MPI_Recv(&yadeDT, 1, MPI_DOUBLE, 0, TAG_YADE_DT, interComm, &status);
		}
		// broadcast recvd yadeDt from localRank = 0.

		MPI_Bcast(&yadeDT,1, MPI_DOUBLE, 0, PstreamGlobals::MPICommunicators_[0]);
	} else {
		MPI_Bcast(&yadeDT,1, MPI_DOUBLE, 0, interComm);
	}


}

void Foam::FoamYade::setSourceZero(){
	forAll(uSource, cellI){
		uSource[cellI] = vector(0,0,0);

		// if (isGaussianInterp){
		if (solverName!="icoFoamYade"){
			pFraction[cellI] = 1.0;
			// normalizedW[cellI] = 0.0;
			uSourceDrag[cellI] = 0.0;
			uParticle[cellI] = vector(0.0,0.0,0.0);
			uInterp[cellI] = vector(0.0,0.0,0.0);
			uCoeff[cellI] = 0.0;
		}

	}
	pVolcontrib.clear();
	globalParticleTotalSetWeight.clear();
	setWeight.clear();
	cellCount.clear();
	clearInCommProcs();
}

void Foam::FoamYade::clearInCommProcs(){
	if (inCommProcs.size()){
		for (const auto& yp : inCommProcs){
			yp->foundBuff.clear();
			yp->foundParticles.clear();
			yp->hydroForceBuff.clear();
			yp->pVolContrib.clear();
			yp->globalParticleTotalSetWeight.clear();
			yp->setWeight.clear();
			yp->uParticleContrib.clear();
		}
		inCommProcs.clear();
	}

}

//TODO
void Foam::FoamYade::calcHydroTimeScale(){
	return;
}

void Foam::FoamYade::sendHydroTimeScale(YadeProc* yProc ){
	// do an all reduce from each yProc.
	return;
}




void Foam::FoamYade::finalizeRun(){
	int value = -1;
	MPI_Bcast(&value, 1, MPI_INT, 0, interComm);
	if (value == 10) MPI_Finalize();
}


/*main driver*/
void Foam::FoamYade::setParticleAction(double dt) {

	deltaT = dt;
	//if (!couplingIsInitialized) {InitializeCoupling();}
	recvYadeIntrs();

	locateAllParticles();

	if (isGaussianInterp){
		if (inCommProcs.size()){
			for (const auto& yProc : inCommProcs){
				buildWeightPartList(yProc.get());
				}
			collectWeights();


			for (const auto& yProc : inCommProcs) {
				buildCellPartList(yProc.get());
			}
			setCellVolFraction();


			for (const auto& yProc : inCommProcs) {
				calcHydroForce(yProc.get());
			}
			updateSources();
		}
	} else {
		if (inCommProcs.size()){

			if (solverName!="icoFoamYade"){
					for (const auto& yProc : inCommProcs){
						buildCellPartList(yProc.get());
						//setCellVolFraction(yProc.get());
						//calcHydroForce(yProc.get());
						//updateSources(yProc.get());
						//calcHydroTorque(yProc.get());
					}
					setCellVolFraction();
			}
			for (const auto &yProc : inCommProcs){
				calcHydroForce(yProc.get());
				calcHydroTorque(yProc.get());
			}
			updateSources();


		}
	}

	sendHydroForceYadeMPI();
	exchangeDT();
}
