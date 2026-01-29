/*  (c) 2019  Deepak Kunhappan  deepak.kn1990@gmail.com, deepak.kunhappan@3sr-grenoble.fr */

#include "FoamYade.H"
#include "PstreamGlobals.H"
#include <mpi.h>
#include <cmath>
#include <string>

void Foam::FoamYade::setScalarProperties(scalar _rhoP, scalar _rhoF, scalar _nu){
	rhoP = _rhoP; rhoF = _rhoF; nu = _nu;
}

void Foam::FoamYade::printMsg(const std::string& msg){
	std::cout << " Rank : " << worldRank << "  " << msg << std::endl;
}


void Foam::FoamYade::InitializeCoupling(const scalar endTime){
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
			yadeProcs.resize(commSzDff - 1);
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

		// recieve range for gaussian interpolation.
	    MPI_Status status;
		MPI_Recv(&rangeCell, 1, MPI_DOUBLE, 0, TAG_RANGECELL, interComm, &status);
	
		if (localRank == 0) {
			MPI_Send(&endTime, 1, MPI_DOUBLE, 0, 111, interComm);
		}
		initFields();
	}
}


void Foam::FoamYade::initFields(){

	forAll(uSource,cellI){
		uSource[cellI] = vector(0.0,0.0,0.0);
		if (isGaussianInterp){
			uParticle[cellI] = vector(0.0,0.0,0.0);
			alpha[cellI] = 1.0;
			uSourceDrag[cellI] =0.0;
			uCoeff[cellI] = 0.0;
			uInterp[cellI] = vector(0.0,0.0,0.0);
		}

	}
	alpha = 1.0;
	interpRange = rangeCell*std::pow(mesh.V()[0], 1.0/3.0);
	//sigmaInterp = interpRange*0.42460; // interp_range/(2sqrt(2ln(2))) filter width half maximum;
	//interpRangeCu = std::pow(interpRange, 3.0);
	sigmaPi = 1.0/(std::pow(M_PI*interpRange*interpRange, 1.5));
	sigma = interpRange / std::sqrt(2 * std::abs(std::log(0.01)));
}



void Foam::FoamYade::sendMeshBbox(){
	//send mesh bbox from point field, min
	if (!couplingIsInitialized) {std::cerr << " Coupling has not been intialized. " << std::endl; return; }
	// get the mesh pointfield (cell vertices),

	point minBound(1e+50, 1e+50, 1e+50);
	point maxBound(-1e+50, -1e+50, -1e+50);

	// Is there a better/faster way to get the mesh bounding box?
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
void Foam::FoamYade::recvYadeIntrs()
{
    // 1) Get the per‐rank particle counts (TAG_SZ_BUFF)
    for (auto& yProc : yadeProcs) {
        MPI_Status status;
        MPI_Recv(
            yProc.numParticlesProc.data(),
            localCommSize,
            MPI_INT,
            yProc.yRank,
            TAG_SZ_BUFF,
            interComm,
            &status
        );
    }

    // 2) Build the list of procs to communicate with, and size their buffers
    inCommProcs.clear();
    for (auto& yProc : yadeProcs) {
        int nP = yProc.numParticlesProc[localRank];
        if (nP > 0) {
            yProc.numParticles      = nP;
            int dims                = fibreCpl ? 16 : 11;
            yProc.particleDataBuff.resize(nP * dims);
            yProc.hydroForceBuff.resize(nP * 6);
            yProc.foundBuff.resize(nP, -1);
            inCommProcs.push_back(std::make_shared<YadeProc>(yProc));
        }
    }

    // 3) Post all non-blocking receives for the real data (TAG_YADE_DATA)
    std::vector<MPI_Request> reqs;
    reqs.reserve(inCommProcs.size());

    for (auto& yPptr : inCommProcs) {
        int count = yPptr->numParticles * (fibreCpl ? 16 : 11);
        MPI_Request req;
        MPI_Irecv(
            yPptr->particleDataBuff.data(),
            count,
            MPI_DOUBLE,
            yPptr->yRank,
            TAG_YADE_DATA,
            interComm,
            &req
        );
        reqs.push_back(req);
    }

    // 4) Wait for all of them to come in
    MPI_Waitall(int(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
}


// serial case
void Foam::FoamYade::allocArrays(int sz, const std::shared_ptr<YadeProc>& yProc){
	yProc->particleDataBuff.clear(); yProc->hydroForceBuff.clear();
	if (!fibreCpl) {
		yProc->particleDataBuff.resize(sz*11);
	} else {
		yProc->particleDataBuff.resize(sz*16);
	}
	yProc->hydroForceBuff.resize(sz*6);
	yProc->foundBuff.resize(sz);
}

// int Foam::FoamYade::getpIndx(const std::vector<std::shared_ptr<YadeParticle>>& particles, const int& pIndx) {
// 	for (std::size_t i = 0; i < particles.size(); ++i) {
// 		if (particles[i]->globalId == pIndx) {
// 			return static_cast<int>(i);
// 		}
// 	}
// 	return -1; 
// }

void Foam::FoamYade::locateAllParticles(){
	for (const auto& yProc : inCommProcs){
		for (int np = 0; np != yProc->numParticles; ++np) {
			vector pos(0,0,0);
			if (!fibreCpl){
				pos.x() = yProc->particleDataBuff[np*11];
				pos.y() = yProc->particleDataBuff[np*11+1];
				pos.z() = yProc->particleDataBuff[np*11+2];

			} else {
				pos.x() = yProc->particleDataBuff[np*16];
				pos.y() = yProc->particleDataBuff[np*16+1];
				pos.z() = yProc->particleDataBuff[np*16+2];
			}

			std::vector<int> cellIds = locatePt(pos);

			if (cellIds.size() && cellIds[0] > -1 ){
				std::shared_ptr<YadeParticle> yParticle = std::make_shared<YadeParticle>();
				yProc->inComm = true;
				yParticle->pos = pos;
				yParticle->cellIds = cellIds; yParticle->inCell = cellIds[0];
				//yParticle->isOwner = true; 


				yParticle->linearVelocity.x() = yProc->particleDataBuff[np*11+3];
				yParticle->linearVelocity.y() = yProc->particleDataBuff[np*11+4];
				yParticle->linearVelocity.z() = yProc->particleDataBuff[np*11+5];

				yParticle->rotationalVelocity.x() = yProc->particleDataBuff[np*11+6];
				yParticle->rotationalVelocity.y() = yProc->particleDataBuff[np*11+7];
				yParticle->rotationalVelocity.z() = yProc->particleDataBuff[np*11+8];

				yParticle->dia = 2*yProc->particleDataBuff[np*11+9];
				yParticle->calcPartVol();
				yParticle->globalId = static_cast<int>(yProc->particleDataBuff[np*11 + 10]);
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
	std::vector<int> sharedCount;
	std::vector<int> rnks;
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
		// // keep indexes of 'shared particle' from each yade proc.
		// for (unsigned i =0; i != rnks.size(); ++i) {
		// 	const std::shared_ptr<YadeProc>& yPrc = inCommProcs[rnks[i]];
		// 	const int& ncount = sharedCount[rnks[i]];
		// 	for (int ii=0; ii != ncount; ++ii) {
		// 		const auto& buff = sharedBuff[rnks[i]][ii];
		// 		const int& pIndx = buff[0];
		// 		const int& shardIndx = getpIndx(yPrc->foundParticles, pIndx);

		// 		if (shardIndx >=  0 ) {
		// 			yPrc->foundParticles[shardIndx]->sharedParticle = true ;
		// 			yPrc->foundParticles[shardIndx]->commRanks.resize(buff.size()-1);
		// 			std::copy(buff.begin()+1, buff.end(), yPrc->foundParticles[shardIndx]->commRanks.begin());
		// 			yPrc->sharedPindxs.push_back(shardIndx);

		// 		} 
		// 	}
		// }


		// // define 'owner' for the shared particles
		// for (const auto& yProc : inCommProcs) {
		// 	for (const auto& inx : yProc->sharedPindxs) {
		// 		const auto& prt = yProc->foundParticles[inx];
		// 		int numCells = prt->cellIds.size();  // our cell count
		// 		std::vector<int> otherCellSz(prt->commRanks.size());

		// 		// send our cell count to other ranks
		// 		std::vector<MPI_Request> reqs;
		// 		for (const auto& rnk : prt->commRanks) {
		// 			MPI_Request req;
		// 			MPI_Isend(&numCells, 1, MPI_INT, rnk, TAG_ID, interComm, &req);
		// 			reqs.push_back(req);
		// 		}

		// 		// receive theirs
		// 		for (size_t n = 0; n < prt->commRanks.size(); ++n) {
		// 			MPI_Status stat;
		// 			MPI_Recv(&otherCellSz[n], 1, MPI_INT, prt->commRanks[n], TAG_ID, interComm, &stat);
		// 		}

		// 		// wait for our sends to complete
		// 		for (auto& req : reqs) {
		// 			MPI_Status stat;
		// 			MPI_Wait(&req, &stat);

		// 		}

		// 		// determine if we are the owner - this part need to be REVIEWED
		// 		bool isOwner = true;

		// 		for (size_t i = 0; i < prt->commRanks.size(); ++i) {
		// 			int otherSz = otherCellSz[i];
		// 			int otherRank = prt->commRanks[i] - commSzDff;
		// 			if (otherSz > numCells || (otherSz == numCells && otherRank < localRank)) {
		// 				isOwner = false;
		// 				break;
		// 			}
		// 		}
		// 		prt->isOwner = isOwner;
		// 	}
		// }

		

// // Step 1: Each rank builds local ownership map
// std::map<int, std::pair<int, int>> localOwnershipInfo; // particle index -> (numCells, localRank)

// for (const auto& yProc : inCommProcs) {
//     for (const auto& inx : yProc->sharedPindxs) {
//         const auto& prt = yProc->foundParticles[inx];
//         localOwnershipInfo[prt->globalId] = std::make_pair((int)prt->cellIds.size(), localRank); 
//     }
// }

// // Step 2: Gather all ownership maps on rank 0
// std::map<int, std::pair<int, int>> globalOwnership;

// if (localRank == 0) {
//     // Start by inserting own data
//     globalOwnership = localOwnershipInfo;

//     for (int rank = 1; rank < localCommSize; ++rank) {
//         int recvSize;
//         MPI_Recv(&recvSize, 1, MPI_INT, rank, 0, PstreamGlobals::MPICommunicators_[0], MPI_STATUS_IGNORE);

//         std::vector<std::pair<int, std::pair<int, int>>> recvData(recvSize);
//         MPI_Recv(recvData.data(), recvSize * sizeof(std::pair<int, std::pair<int, int>>), MPI_BYTE, rank, 1, PstreamGlobals::MPICommunicators_[0], MPI_STATUS_IGNORE);

//         for (const auto& [idx, data] : recvData) {
//             if (globalOwnership.find(idx) == globalOwnership.end() ||
//                 data.first > globalOwnership[idx].first ||
//                 (data.first == globalOwnership[idx].first && data.second < globalOwnership[idx].second)) {
//                 globalOwnership[idx] = data;
//             }
//         }
//     }
// } else {
//     // Send to rank 0
//     int sendSize = localOwnershipInfo.size();
//     std::vector<std::pair<int, std::pair<int, int>>> sendData(localOwnershipInfo.begin(), localOwnershipInfo.end());

//     MPI_Send(&sendSize, 1, MPI_INT, 0, 0, PstreamGlobals::MPICommunicators_[0]);
//     MPI_Send(sendData.data(), sendSize * sizeof(std::pair<int, std::pair<int, int>>), MPI_BYTE, 0, 1, PstreamGlobals::MPICommunicators_[0]);
// }

// // Step 3: Broadcast final owners to all ranks
// std::map<int, int> finalOwner; // particle index -> ownerRank

// if (localRank == 0) {
//     for (const auto& [idx, data] : globalOwnership) {
//         finalOwner[idx] = data.second;
//     }
//     int bcastSize = finalOwner.size();
//     std::vector<std::pair<int, int>> bcastData(finalOwner.begin(), finalOwner.end());
//     MPI_Bcast(&bcastSize, 1, MPI_INT, 0, PstreamGlobals::MPICommunicators_[0]);

//     MPI_Bcast(bcastData.data(), bcastSize * sizeof(std::pair<int, int>), MPI_BYTE, 0, PstreamGlobals::MPICommunicators_[0]);

// } else {
//     int bcastSize;
//     MPI_Bcast(&bcastSize, 1, MPI_INT, 0, PstreamGlobals::MPICommunicators_[0]);
//     std::vector<std::pair<int, int>> bcastData(bcastSize);
//     MPI_Bcast(bcastData.data(), bcastSize * sizeof(std::pair<int, int>), MPI_BYTE, 0, PstreamGlobals::MPICommunicators_[0]);

//     for (const auto& [idx, rank] : bcastData) {
//         finalOwner[idx] = rank;
//     }
// }

// // Step 4: Set ownership locally
// for (const auto& yProc : inCommProcs) {
//     for (const auto& inx : yProc->sharedPindxs) {
//         auto& prt = yProc->foundParticles[inx];
//         prt->isOwner = (finalOwner[prt->globalId] == localRank);
//     }
// }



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

void Foam::FoamYade::buildWeightPartList(YadeProc* yProc) {
//  build contribution from particles to the grid from a given yade Proc.
	if (! yProc->foundParticles.size() ) { return; }
		calcInterpWeightGaussian(yProc->foundParticles);
		for (auto& prt : yProc->foundParticles) {
			double  weigthValue=0;
			for (unsigned int i =0 ; i != prt->interpCellWeight.size(); ++i){
				const label& cellId = prt->interpCellWeight[i].first;
				const double& weight = prt->interpCellWeight[i].second;
				weigthValue += weight;
			}
			setWeightContr(prt->globalId, weigthValue);
		}
}

void Foam::FoamYade::setPvolContrib(const int& cellId, const double& pVol, const vector& pVel, const double& weight) {
	// if empty insert contribution,
	if (! pVolcontrib.size() ) {
			pVolcontrib.insert({cellId, std::make_tuple(pVol, pVel, weight)});
			cellCount.push_back(std::make_pair(cellId, 1));
			return;
	}
	std::map<int, std::tuple<double, vector,double> >::iterator it = pVolcontrib.find(cellId);
	if ( it == pVolcontrib.end()) {
		pVolcontrib.insert({cellId, std::make_tuple(pVol, pVel, weight)});
		cellCount.push_back(std::make_pair(cellId,1));
	} else {
		std::get<0>(it->second) += pVol;
		std::get<1>(it->second) += pVel;
		std::get<2>(it->second) += weight;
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

	}
}

void Foam::FoamYade::incrementCellCount(const int& cellId) {
	for (auto& cellC : cellCount) {
		if (cellC.first == cellId) {cellC.second += 1;}
	}
}


void Foam::FoamYade::setCellVolFraction(){
	// set the fluid vol fraction and particle velocity to the grid;
	if (!pVolcontrib.size()) {return; }
	for (const auto& iv : pVolcontrib) {
		const int& cellId = iv.first;
		const double& pVol = std::get<0>(iv.second) / mesh.V()[cellId];  // Access volume
		const vector& pVel = std::get<1>(iv.second) / mesh.V()[cellId];  // Access velocity
		const double& weight = std::get<2>(iv.second);  // Access weight
		const double& vfrc = 1.0 - pVol;
		alpha[cellId] = (vfrc > 0.10 && vfrc < 1.0 ) ? vfrc : 0.10;
		uParticle[cellId] = pVel;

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

void Foam::FoamYade::calcInterpWeightGaussian(
    std::vector<std::shared_ptr<YadeParticle>>& yParticles
) {
    // Precompute 1/(2σ²) once
    const double inv2Sigma2 = 1.0/(2.0 * sigma * sigma);
    const auto& centers     = mesh.C();        // direct reference to cell‑centers
    const size_t P          = yParticles.size();
    if (P == 0) return;

    for (size_t p = 0; p < P; ++p) {
        auto& prt = yParticles[p];
        auto& ids = prt->cellIds;
        const size_t N = ids.size();
        if (N == 0) continue;

        auto& wList = prt->interpCellWeight;
        wList.clear();
        wList.reserve(N);

        // Cache the particle’s position once
        const double px = prt->pos.x();
        const double py = prt->pos.y();
        const double pz = prt->pos.z();

        double allwt = 0.0;

        for (size_t i = 0; i < N; ++i) {
            int cid = ids[i];
            const auto& C = centers[cid];

            // squared distance
            const double dx = C.x() - px;
            const double dy = C.y() - py;
            const double dz = C.z() - pz;
            const double d2 = dx*dx + dy*dy + dz*dz;

            // single exp call, no pow
            const double w = std::exp(-d2 * inv2Sigma2);
            allwt += w;
            wList.emplace_back(cid, w);
        }

        // If you need normalized weights, uncomment:
        // for (auto& cw : wList) { cw.second /= allwt; }
    }
}



void Foam::FoamYade::calcInterpWeightGaussianNormal(
    std::vector<std::shared_ptr<YadeParticle>>& yParticles
) {
    // Precompute once
    const double inv2Sigma2 = 1.0/(2.0 * sigma * sigma);
    const auto& centers     = mesh.C();            // contiguous array of cell‑centers
    const size_t P          = yParticles.size();
    if (P == 0) return;

    for (size_t p = 0; p < P; ++p) {
        auto& prt     = yParticles[p];
        auto& ids     = prt->cellIds;
        const size_t N = ids.size();
        if (N == 0) continue;

        // Look up total weight once
        const double totalSet = globalParticleTotalSetWeight[prt->globalId];

        auto& normList = prt->interpCellWeightNormal;
        normList.clear();
        normList.reserve(N);

        // Cache the particle position
        const auto px = prt->pos.x();
        const auto py = prt->pos.y();
        const auto pz = prt->pos.z();

        for (size_t i = 0; i < N; ++i) {
            int   cid = ids[i];
            const auto& C = centers[cid];

            // squared distance
            const double dx = C.x() - px;
            const double dy = C.y() - py;
            const double dz = C.z() - pz;
            const double d2 = dx*dx + dy*dy + dz*dz;

            // one exp + one divide
            const double w = std::exp(-d2 * inv2Sigma2) / totalSet;
            normList.emplace_back(cid, w);
        }
    }
}


void Foam::FoamYade::calcHydroForce(YadeProc* yProc){
	// calculate hydrodyamic forces, source terms from each yade proc.

	if (!yProc->foundParticles.size()) {return; }
	for (const auto & prt : yProc->foundParticles){
		initParticleForce(prt.get());
		if (isGaussianInterp) {
			hydroDragForce(prt.get());
			archimedesForce(prt.get());
		} else {
			stokesDragForce(prt.get());
		}

	}
}

/* Forces */

void Foam::FoamYade::initParticleForce(YadeParticle* prt){
	prt->hydroForce = vector(0,0,0);
	prt->hydroTorque = vector(0,0,0);
}


void Foam::FoamYade::hydroDragForce(YadeParticle*  prt){

	if (!prt->interpCellWeightNormal.size()){return; }
	vector uf(0,0,0);
	double alpha_p = 0.0;
	double pv = 0.0;

	for (const auto& idwt : prt->interpCellWeightNormal){
		const double& wt = idwt.second;
		uf += (U[idwt.first]*wt);
		alpha_p += (1-alpha[idwt.first])*wt;
		pv += (prt->vol)*wt;
	}


	double alpha_f = 1-alpha_p;
	const vector urelvel = (uf-prt->linearVelocity);
	const double magUR = mag(urelvel);
	const double Re =  ((magUR*prt->dia)/nu);
	double cd = 0;
	if (Re > small) cd = Re < 1000 ? (24/(Re))*(1+(0.15*std::pow(Re, 0.687))) : 0.44;
	double coeff;

	if (alpha_f > 0.8){
		coeff = 0.75*cd*alpha_f*alpha_p*(1/prt->dia)*rhoF*magUR*std::pow(alpha_f, -2.65);
	} else {
		const double& mu_f = nu*rhoF;
		const double& alpha_pSq = std::pow(alpha_p, 2);
		const double& dpSq = std::pow(prt->dia, 2);
		const double alphaF_clamp = std::max(alpha_f, 1e-8);
		double cf1 = 150*mu_f*(alpha_pSq)*(1/(alphaF_clamp*dpSq));
		double cf2 = 1.75*alpha_p*rhoF*(1/(prt->dia*alphaF_clamp))*magUR;
		coeff = cf1+cf2;
	}
	vector hf = pv*coeff*urelvel*(1.0/alpha_p);

 	prt->hydroForce += hf;

	for (const auto& idwt : prt->interpCellWeightNormal){
		const double& wt = idwt.second;
		double ooCellVol = pv/(rhoF*mesh.V()[idwt.first]); 
		uInterp[idwt.first] +=  (U[idwt.first]*wt);
		uSourceDrag[idwt.first] += (-coeff*wt*ooCellVol);
}

}


void Foam::FoamYade::addedMassForce(YadeParticle* prt){
	//if (!prt->isOwner) {return; }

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
		const double& ooCellVol = 1./(mesh.V()[id]*rhoF);
		uSource[id] = uSource[id]+ (-f*wt*ooCellVol);
	}

}

void Foam::FoamYade::archimedesForce(YadeParticle* prt) {
	//if (!prt->isOwner) {return; }

	vector divt(0,0,0); vector pg(0,0,0); double pv = 0.0;

	for (unsigned i =0 ; i != prt->interpCellWeightNormal.size(); ++i) {
		const int& cellId = prt->interpCellWeightNormal[i].first;
		const double& wt = prt->interpCellWeightNormal[i].second;
		pv +=  (prt->vol*wt);
		divt = divt + (divT[cellId]*wt*rhoF);
		pg   =  pg + (gradP[cellId]*rhoF*wt);
	}


	const vector& f = (prt->vol)*(-pg+divt);
	prt->hydroForce += f;

// 	for (unsigned i = 0; i != prt->interpCellWeight.size(); ++i){
// 		const int& cellId = prt->interpCellWeight[i].first;
// 		const double& wt = prt->interpCellWeight[i].second;
// 		const double& ooCellVol = 1./(mesh.V()[cellId]*rhoF);
// 		uSource[cellId] = uSource[cellId] + (-f*wt*ooCellVol);
// 	}
}

void Foam::FoamYade::stokesDragForce(YadeParticle* prt) {
	autoPtr<interpolation<vector> > interpVel = interpolation<vector>::New("cell", U);
	const vector& uFluid = interpVel->interpolate(prt->pos, prt->inCell);
	const double& coeff = 3*M_PI*(prt->dia)*nu*rhoF;
	const double& ooCellVol = 1./(mesh.V()[prt->inCell]*rhoF);
	prt->hydroForce = coeff*(uFluid-prt->linearVelocity);
	uSource[prt->inCell]  += (-1*ooCellVol*prt->hydroForce);
}

void Foam::FoamYade::stokesDragTorque(YadeParticle* prt) {

	autoPtr<interpolation<tensor> > interpGradV = interpolation<tensor>::New("cell", vGrad);
	const tensor& vGradPt = interpGradV->interpolate(prt->pos, prt->inCell);
	scalar s1 = vGradPt.zy() - vGradPt.yz(); scalar s2 = vGradPt.zx() - vGradPt.xz(); scalar s3 = vGradPt.yx() - vGradPt.xy();
	vector wfluid(s1,s2,s3);
	prt->hydroTorque = M_PI*(pow(prt->dia, 3))*(wfluid-prt->rotationalVelocity)*nu*rhoF;
}

// void Foam::FoamYade::(YadeProc* yProc) {
//
// 	for (unsigned i =0; i != yProc->pVolContrib.size(); ++i) {
// 		const label& cellId = yProc->pVolContrib[i].first;
// 		uSourceDrag[cellId] = alpha[cellId]*uSourceDrag[cellId];
// 		uSource[cellId] = alpha[cellId]*uSource[cellId];
// 	}
// }

void Foam::FoamYade::updateSources() {

	if (!pVolcontrib.size()) {return; }

	for (const auto& iv : pVolcontrib) {
		const int& cellId = iv.first;
		const double alphaf = alpha[cellId]; const double alphap = 1-alpha[cellId];
		// uCoeff[cellId] = mag(U[cellId]) > small ? (U[cellId] & uInterp[cellId])/(mag(U[cellId])) : 0.0;
		// uSourceDrag[cellId] = uSourceDrag[cellId]/(alphap*alphaf);
		// uCoeff[cellId] = uCoeff[cellId]*uSourceDrag[cellId];
		uCoeff[cellId] = uSourceDrag[cellId];
	}
/*
	for (const auto& cellC : cellCount) {
		uSourceDrag[cellC.first] = uSourceDrag[cellC.first]/(cellC.second);
	}*/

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
			prt->hydroTorque += M_PI*(pow(prt->dia, 3))*(wfluid-prt->rotationalVelocity)*nu*rhoF;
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

		if (isGaussianInterp){
			alpha[cellI] = 1.0;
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
    recvYadeIntrs();
    locateAllParticles();

	if (isGaussianInterp){

		if (inCommProcs.size()){
			for (const auto& yProc : inCommProcs){
// 				buildCellPartList(yProc.get());
				buildWeightPartList(yProc.get());
				//setCellVolFraction(yProc.get());
				//calcHydroForce(yProc.get());
				//updateSources(yProc.get());
 				//calcHydroTorque(yProc.get());
			}
		}

		collectWeights();

		if (inCommProcs.size()){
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
			for (const auto &yProc : inCommProcs){
				calcHydroForce(yProc.get());
				calcHydroTorque(yProc.get());
			}
		}
	}
	sendHydroForceYadeMPI();
	exchangeDT();
}

void Foam::FoamYade::finalizeRunSig() {
	if (localRank == 0)
	{
		std::cout << " !==== FOAM ====> sending termination signal to YADE " << "\n";
		int sigTerm  = 999;
		if (!serialYade)
		{
			for (int yRank = 0; yRank != commSzDff - 1; ++yRank)
				MPI_Send(&sigTerm, 1, MPI_INT, yRank, 9999, interComm);
		}
		else {
			MPI_Send(&sigTerm, 1, MPI_INT, 0, 9999, interComm);
		}

	} else { return; }
}
