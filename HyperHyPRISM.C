// This code is part of the project "Ligra: A Lightweight Graph Processing
// Framework for Shared Memory", presented at Principles and Practice of 
// Parallel Programming, 2013.
// Copyright (c) 2013 Julian Shun and Guy Blelloch
//
// Permission is hereby granted, free of charge, to any person obtaining a
// copy of this software and associated documentation files (the
// "Software"), to deal in the Software without restriction, including
// without limitation the rights (to use, copy, modify, merge, publish,
// distribute, sublicense, and/or sell copies of the Software, and to
// permit persons to whom the Software is furnished to do so, subject to
// the following conditions:
//
// The above copyright notice and this permission notice shall be included
// in all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
// OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
// MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
// NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
// LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
// OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
// WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
#define HYPER 1
#include "hygra.h"
#include <ctime>
#include <cstdlib>
#include <omp.h>
#include <random>
#define partition
#define parallelRes
uintE* default_ptr=nullptr;
struct BFS_F {
  uintE* Parents;
  BFS_F(uintE* _Parents) : Parents(_Parents) {}
  inline bool update (uintE s, uintE d) { //Update
    if(Parents[d] == UINT_E_MAX) { Parents[d] = s; return 1; }
    else return 0;
  }
  inline bool updateAtomic (uintE s, uintE d){ //atomic version of Update
    return (CAS(&Parents[d],UINT_E_MAX,s));
  }
  //cond function checks if vertex has been visited yet
  inline bool cond (uintE d) { return (Parents[d] == UINT_E_MAX);  } 
};

struct CCRoots_F {
  uintE* SrcIDs, *DestIDs, *DestPrevIDs;
  CCRoots_F(uintE* _SrcIDs, uintE* _DestIDs, uintE* _DestPrevIDs) : 
    SrcIDs(_SrcIDs), DestIDs(_DestIDs), DestPrevIDs(_DestPrevIDs) {}
  inline bool update(uintE s, uintE d){ //Update function writes min ID
    uintE origID = DestIDs[d];
    if(SrcIDs[s] < origID) {
      DestIDs[d] = min(origID,SrcIDs[s]);
      if(origID == DestPrevIDs[d]) return 1;
    } return 0; }
  inline bool updateAtomic (uintE s, uintE d) { //atomic Update
    uintE origID = DestIDs[d];
    return (writeMin(&DestIDs[d],SrcIDs[s]) && origID == DestPrevIDs[d]);
  }
  inline bool cond (uintE d) { return (DestPrevIDs[d] != (UINT_E_MAX-1)); } //do not go to cross hyperedge and other side of the partition
};

struct CC_Update_F {
  uintE* SrcIDs, *DestIDs, *DestPrevIDs;
  CC_Update_F(uintE* _SrcIDs, uintE* _DestIDs, uintE* _DestPrevIDs) : 
    SrcIDs(_SrcIDs), DestIDs(_DestIDs), DestPrevIDs(_DestPrevIDs) {}
  inline bool update(uintE s, uintE d){ //Update function writes min ID
    uintE origID = DestIDs[d];
    if(SrcIDs[s] < origID) {
      DestIDs[d] = min(origID,SrcIDs[s]);
      if(origID == DestPrevIDs[d]) return 1;
    } return 0; }
  inline bool updateAtomic (uintE s, uintE d) { //atomic Update
    uintE origID = DestIDs[d];
    return (writeMin(&DestIDs[d],SrcIDs[s]) && origID == DestPrevIDs[d]);
  }
  inline bool cond (uintE d) { return cond_true(d); } //does nothing
};

//function used by vertex map to sync prevIDs with IDs
struct CC_Copy_F {
  uintE* IDs, *prevIDs;
  CC_Copy_F(uintE* _IDs, uintE* _prevIDs) :
    IDs(_IDs), prevIDs(_prevIDs) {}
  inline bool operator () (uintE i) {
    prevIDs[i] = IDs[i];
    return 1; }};

template <class vertex>
uintE* findCC(hypergraph<vertex>& GA, uintE &totalCC,  uintE* &CCsVmapping){ //, uintE* &CCsVmappingRe) {
  long nv = GA.nv, nh = GA.nh;
  uintE* IDsV = newA(uintE,nv), *prevIDsV = newA(uintE,nv);
  uintE* IDsH = newA(uintE,nh);
  uintE *prevIDsH = newA(uintE,nh);
  {parallel_for(long i=0;i<nv;i++) IDsV[i] = i;} //initialize unique IDs
  {parallel_for(long i=0;i<nh;i++) IDsH[i] = prevIDsH[i] = UINT_E_MAX;}
  bool* frontier = newA(bool,nv);
  {parallel_for(long i=0;i<nv;i++) frontier[i] = 1;}
  vertexSubset FrontierV(nv,nv,frontier); //initial frontier contains all vertices
  hyperedgeSubset FrontierH(nh);
  while(1){ //iterate until IDs converge
    hyperedgeMap(FrontierH,CC_Copy_F(IDsH,prevIDsH));
    hyperedgeSubset output = vertexProp(GA, FrontierV, CC_Update_F(IDsV,IDsH,prevIDsH));
    FrontierH.del();
    FrontierH = output;
    if(FrontierH.isEmpty()) break;
    vertexMap(FrontierV,CC_Copy_F(IDsV,prevIDsV));
    output = hyperedgeProp(GA, FrontierH, CC_Update_F(IDsH,IDsV,prevIDsV));
    FrontierV.del();
    FrontierV = output;
    if(FrontierV.isEmpty()) break;
  }
  FrontierV.del(); FrontierH.del(); 
  free(IDsH); 
  free(prevIDsV); 
  free(prevIDsH);
  auto CCsV = array_imap<uintE>(nv+1);
  auto CCsVbool = array_imap<bool>(nv);
  {parallel_for(long i=0;i<nv;i++){ CCsV[i] = 0;CCsVbool[i]=false;}}
   CCsV[nv]=0;
  {parallel_for(long i=0;i<nv;i++){ 
	if(CCsV[IDsV[i]]==0) {
		CCsV[IDsV[i]]=1; 
		CCsVbool[IDsV[i]]=true;
	}
  }}
  totalCC = pbbs::scan_add(CCsV, CCsV);
  {parallel_for(long i=0;i<nv;i++) 
    {   if(CCsVbool[i]) {
		CCsVmapping[i] = CCsV[i];
	}
  }}
  return IDsV;
}

template <class vertex>
bool resolve(hypergraph<vertex>& SSg, uintE id, uintE* &ParentsV, uintE* &ParentsH, uintE* &HyperTree, uintE &pd_deleted){
		bool deleted =false;
  		long nv = SSg.nv, nh = SSg.nh, mh = SSg.mh, avgV = mh/nv;
  		{parallel_for(long i=0;i<nv;i++) ParentsV[i] = UINT_E_MAX;}
  		{parallel_for(long i=0;i<nh;i++) {
			if(HyperTree[i] == 1) ParentsH[i] = UINT_E_MAX;
			else ParentsH[i] = UINT_E_MAX-1;
      		}}
  		uintE deg = SSg.H[id].getOutDegree();
	  	uintE random = rand()%deg;
		long selected = SSg.H[id].getOutNeighbor(random);
		ParentsV[selected]=selected;
		HyperTree[id]=0;
		ParentsH[id] = UINT_E_MAX-1;
    		vertexSubset FrontierV(nv, selected);
		while(1) {
	   		hyperedgeSubset output = vertexProp(SSg, FrontierV, BFS_F(ParentsH));
 	   		FrontierV.del();
  	   		FrontierV = output; //set new frontier
    			if(FrontierV.isEmpty()) break;
    			output = hyperedgeProp(SSg, FrontierV, BFS_F(ParentsV));	
    			FrontierV.del();
    			FrontierV = output; //set new frontier
    			if(FrontierV.isEmpty()) break;
				bool missedBFS = false;
				{parallel_for(long i=0;i<deg;i++) if(ParentsV[SSg.H[id].getOutNeighbor(i)] == UINT_E_MAX) missedBFS = true;} 
				if(missedBFS == false) break;
		}
		FrontierV.del();
 		bool missedBFS = false;
 		{parallel_for(long i=0;i<deg;i++) if(ParentsV[SSg.H[id].getOutNeighbor(i)] == UINT_E_MAX) missedBFS = true;} 
	     	if(missedBFS == false) { /*can be eliminated*/ 
			pd_deleted++;
			deleted = true;
			if(pd_deleted % 50 == 0)
				cout<<"# Deleted "<<pd_deleted<<endl; //<<" and sum "<<pd_deleted_sum<<endl;
  }
  else HyperTree[id]=1;
  return deleted;
}

template <class vertex>
bool resolve(hypergraph<vertex>& SSg, uintE id, uintE* &ParentsV, uintE* &ParentsH, uintE* &essentialH, uintE* &HyperTree, 
				bool* &usedH, uintE &pd_deleted, uintE* &countV, uintE* &reverseMapH, bool reverse){
		bool deleted =false;
  		long nv = SSg.nv, nh = SSg.nh, mh = SSg.mh, avgV = mh/nv;
  		{parallel_for(long i=0;i<nv;i++) ParentsV[i] = UINT_E_MAX;}
  		{parallel_for(long i=0;i<nh;i++) {
			if(HyperTree[i] == 1) ParentsH[i] = UINT_E_MAX;
			else ParentsH[i] = UINT_E_MAX-1;
			usedH[i]=false;
      		}}
  		uintE deg = SSg.H[id].getOutDegree();
	  	uintE random = rand()%deg;
		long selected = SSg.H[id].getOutNeighbor(random);
		ParentsV[selected]=selected;
		HyperTree[id]=0;
		ParentsH[id] = UINT_E_MAX-1;
    		vertexSubset FrontierV(nv, selected);
		uintE round=0;
		while(1) {
	   		hyperedgeSubset output = vertexProp(SSg, FrontierV, BFS_F(ParentsH));
 	   		FrontierV.del();
  	   		FrontierV = output; //set new frontier
    			if(FrontierV.isEmpty()) break;
			round++;
    			output = hyperedgeProp(SSg, FrontierV, BFS_F(ParentsV));
    			FrontierV.del();
    			FrontierV = output; //set new frontier
    			if(FrontierV.isEmpty()) break;	
			bool missedBFS = false;
			{parallel_for(long i=0;i<deg;i++) if(ParentsV[SSg.H[id].getOutNeighbor(i)] == UINT_E_MAX) missedBFS = true;} 
			if(missedBFS == false) break;
		}
		FrontierV.del();
 		bool missedBFS = false;
 		{parallel_for(long i=0;i<deg;i++) if(ParentsV[SSg.H[id].getOutNeighbor(i)] == UINT_E_MAX) missedBFS = true;} 
	        if(missedBFS == false) { /*can be eliminated*/ 
			pd_deleted++;
			deleted = true;
			if(pd_deleted % 50 == 0)
				cout<<"# Deleted "<<pd_deleted<<endl;
  		}
  		else HyperTree[id]=1;
  		return deleted;
	}

template <class vertex>
 hypergraph<symmetricVertex>  createShortcutHypergraph(hypergraph<vertex>& SSg, uintE* &ParentsV_P, uintE* &ParentsH_P, uintE* &essentialH,
					uintE* &HyperTree, hyperedgeSubset FrontierV_P, uintE sizeP, 
					uintE* &reverseMapH_P, uintE* &HyperTree_P, uintE &nonShc, bool chunkByChunk, hyperedgeSubset FrontierV_Pfull, double &ttCC) {
	uintE nv=SSg.nv;
	uintE nh=SSg.nh;
	timer tPDCC;
	double ttPDCC=0;
	uintE* roots_VP=newA(uintE,nh);
	uintE* roots_LP=newA(uintE,nh);
  	auto roots_VP_ids = array_imap<uintE>(nv+1);
  	auto roots_VPextra_ids = array_imap<uintE>(nv+1);
  	auto roots_LP_ids = array_imap<uintE>(nv+1);
        cout<<"Chunk "<<FrontierV_P.size()<<" and full "<<FrontierV_Pfull.size()<<endl;
  	uintE* IDsV = newA(uintE,nv), *prevIDsV = newA(uintE,nv);
	uintE* IDsH = newA(uintE,nh);
	uintE *prevIDsH = newA(uintE,nh);
  	{parallel_for(long i=0;i<nh;i++) {
		roots_VP[i]=UINT_E_MAX;
		roots_LP[i]=UINT_E_MAX;
		if(HyperTree[i]==1) {
			if(ParentsH_P[i]==UINT_E_MAX)  		// unvisited in V-P
				IDsH[i] = prevIDsH[i] = UINT_E_MAX;
			else if(FrontierV_P.isIn(i)) {   	//cross in consideration
				if(essentialH[i]==1)  		//lone
					IDsH[i] = prevIDsH[i] = UINT_E_MAX;
				else				//non lone
					IDsH[i] = prevIDsH[i] = (UINT_E_MAX-1);
			}
			else if(chunkByChunk &&  FrontierV_Pfull.isIn(i)) {   	//cross deferred to be used for CCs on right
				IDsH[i] = prevIDsH[i] = UINT_E_MAX;
			}
			else					//in P   
				IDsH[i] = prevIDsH[i] = UINT_E_MAX-1;	
		}						
		else IDsH[i] = prevIDsH[i] = UINT_E_MAX-1;
	}}
	// Roots for lone+ cross hyperedges
	uintE sizeF;
	if(chunkByChunk)
		sizeF = FrontierV_Pfull.size();
	else
		sizeF = FrontierV_P.size();


 	{parallel_for(long j=0;j<nh;j++) {
	 uintE id=j;
	 if(HyperTree[id]==1) {
  	   uintE deg = SSg.H[id].getOutDegree();
	   if(/*!chunkByChunk || */FrontierV_P.isIn(id)) {
		if(essentialH[id]==1) { //Lone hyperedge
  			for(uintE k=0;k<deg;k++) {
	    			uintE vid = SSg.H[id].getOutNeighbor(k);
    				if(ParentsV_P[vid]==UINT_E_MAX) {
					roots_VP[id]= vid;
					if(roots_LP[id]!=UINT_E_MAX) break;
				}
    				if(ParentsV_P[vid]!=UINT_E_MAX) {
					roots_LP[id]= vid;
					if(roots_VP[id]!=UINT_E_MAX) break;
				}
			}
			if(roots_VP[id]==UINT_E_MAX) cout<<"A lone hyperedge that has no end point in V-P"<<endl;
		}
		else if(essentialH[id]==0) {  // A cross hyperedge to be resolved
			roots_VP[id]=UINT_E_MAX-1;
			roots_LP[id]=UINT_E_MAX-1;
			// Do not consider non lone cross hyperedges while finding CCs and shortcuts
			}
	   }
	   else if(chunkByChunk && FrontierV_Pfull.isIn(id)){   // A cross hyperedge deferred meeds to have a visited vertex as root on both left and right
  			for(uintE k=0;k<deg;k++) {
	    			uintE vid = SSg.H[id].getOutNeighbor(k);
    				if(ParentsV_P[vid]==UINT_E_MAX) {
					roots_VP[id]= vid;
					roots_LP[id]= vid;
					break;
				}
			}
			if(roots_LP[id] == UINT_E_MAX)
	    			roots_LP[id] = SSg.H[id].getOutNeighbor(0);
	   }
	 }	
	}}
	//create shortcuts in V-P
	bool* roots_VP_bool=newA(bool,nv);	
	bool* roots_VP_bool2=newA(bool,nv);	
	bool* roots_LP_bool=newA(bool,nv);	
	bool* roots_LP_bool2=newA(bool,nv);	
  	{parallel_for(long i=0;i<nv;i++) {
		roots_VP_bool[i]=false;
		roots_VP_bool2[i]=false;
		roots_VP_ids[i]=0;
		roots_VPextra_ids[i]=0;
		roots_LP_bool[i]=false;
		roots_LP_bool2[i]=false;
		roots_LP_ids[i]=0;
	}}
        roots_VP_ids[nv]=0;
        roots_VPextra_ids[nv]=0;
        roots_LP_ids[nv]=0;
  	{parallel_for(long i=0;i<nh;i++) {
		uintE vid= roots_VP[i];
		uintE vidL= roots_LP[i];
		if(vidL<(UINT_E_MAX-1)) { //cross he left side Or deferred cross he
			if(roots_LP_bool[vidL]!=true) {
				roots_LP_bool[vidL] = true;
				roots_LP_bool2[vidL] = true;
				roots_LP_ids[vidL]=1;
			}
		}
		if(vid<(UINT_E_MAX-1)) { //cross he lone right side or deferred cross he
			if(ParentsV_P[vid]==UINT_E_MAX && roots_VP_bool[vid]!=true) {
				roots_VP_bool[vid] = true;
				roots_VP_bool2[vid] = true;
				roots_VP_ids[vid]=1;
			}
		}	
		if(vid==UINT_E_MAX-1) { //cross he not lone
		   uintE deg=SSg.H[i].getOutDegree();
		   bool flag=false;   //found an unviisted vertex in V-P??
		   for(uintE j=0;j<deg;j++) {
		   	uintE vId=SSg.H[i].getOutNeighbor(j);
			if(ParentsV_P[vId]==UINT_E_MAX) {   //right side
			    if(roots_VP_bool[vId]!=true) {
				roots_VP_bool[vId] = true;
				roots_VP_bool2[vId] = true;
				roots_VP_ids[vId]=1;	
			    }
			    flag=true;
			}else {//left side
			    if(roots_LP_bool[vId]!=true) {
				roots_LP_bool[vId] = true;
				roots_LP_bool2[vId] = true;
				roots_LP_ids[vId]=1;
			    }
			}	
		   }	
		   if(flag==false) roots_VP[i] = UINT_E_MAX;
		}
	}}	
  	{parallel_for(long i=0;i<nv;i++) {
		if(ParentsV_P[i]==UINT_E_MAX)
			if(roots_VP_bool[i]) IDsV[i] = i;
			else IDsV[i] = UINT_E_MAX;
		else	IDsV[i] = prevIDsV[i] = UINT_E_MAX-1;
	}}
  	uintE totalCrossL = pbbs::scan_add(roots_LP_ids, roots_LP_ids);
	cout<<" actual number of roots from cross He on the left "<<totalCrossL<<endl;
  	uintE totalCross = pbbs::scan_add(roots_VP_ids, roots_VP_ids);
	cout<<" actual number of roots from cross He on the right "<<totalCross<<endl;
  	{parallel_for(long i=0;i<nv;i++) {
		if(ParentsV_P[i]==UINT_E_MAX)  	roots_VP_bool[i] = true;
		else				roots_VP_bool[i] = false;
	}}
    	vertexSubset FrontierRoots(nv,nv-sizeP,roots_VP_bool);
  	hyperedgeSubset FrontierH(nh);
       tPDCC.start();
  	while(1){ //iterate until IDs converge
    		hyperedgeMap(FrontierH,CC_Copy_F(IDsH,prevIDsH));
  	  	hyperedgeSubset output = vertexProp(SSg, FrontierRoots, CCRoots_F(IDsV,IDsH,prevIDsH));
  	  	FrontierH.del();
  	  	FrontierH = output;
  	  	if(FrontierH.isEmpty()) break;
  	  	vertexMap(FrontierRoots,CC_Copy_F(IDsV,prevIDsV));
  	  	output = hyperedgeProp(SSg, FrontierH, CCRoots_F(IDsH,IDsV,prevIDsV));
    		FrontierRoots.del();
    		FrontierRoots = output;
    		if(FrontierRoots.isEmpty()) break;
  	}
        tPDCC.stop();
	ttCC=tPDCC.total();
  cout<<"CCs found on the right in "<<endl;
  free(IDsH); 
  free(prevIDsV); 
  free(prevIDsH);
 // Create shortcutSSg - use IDsV
  uintE* CCrightMap = newA(uintE,nv);
  	{parallel_for(long i=0;i<=nv;i++) {
		roots_VP_ids[i] = 0;
	}}
  {parallel_for(long i=0;i<nv;i++) {
	CCrightMap[i]=UINT_E_MAX;
	if(roots_VP_bool2[i]) {
		uintE vCC = IDsV[i];
		if(vCC<(UINT_E_MAX-1) && roots_VP_ids[vCC] == 0)
			roots_VP_ids[vCC] = 1;
  	}
  }}
  	uintE CCright = pbbs::scan_add(roots_VP_ids, roots_VP_ids);
	cout<<" CCs in V-P "<<CCright<<endl;
  {parallel_for(long i=0;i<nv;i++) {
	if(roots_VP_bool2[i]) { 
		uintE vCC = IDsV[i];
		CCrightMap[i] = roots_VP_ids[vCC];
	}
  }}

  uintE nh_find = 1 + FrontierV_P.size() + CCright; // 1 added because left side is all connected coming from a BFS..!!
  cout<<"nh found to be "<<nh_find<<endl;
  cout<<"Average no of roots in a CC on the right "<<(float)totalCross/CCright<<endl;
  uintE* CCsright=newA(uintE,totalCross);
  auto CCsrightCount= array_imap<uintE>(CCright+1);
  auto CCsrightCount2= array_imap<uintE>(CCright+1);
  {parallel_for(long i=0;i<=CCright;i++) CCsrightCount[i]=0;}
  {parallel_for(long i=0;i<nv;i++) {
	if(roots_VP_bool2[i]) {
		uintE CCid= CCrightMap[i];
   		volatile uintE oldV, newV; 
    		do { 
	    		oldV = CCsrightCount[CCid]; newV = oldV +1;
    		   } while(!CAS(&CCsrightCount[CCid],oldV,newV));
		
	}
  }}
  {parallel_for(long i=0;i<=CCright;i++) CCsrightCount2[i]=CCsrightCount[i];}
  uintE CCrightTotal = pbbs::scan_add(CCsrightCount, CCsrightCount);
  cout<<"Should be same || TotalRoots "<<totalCross<<" and CCsightTotal "<<CCrightTotal<<endl;
  {parallel_for(long i=0;i<nv;i++) {
	if(roots_VP_bool2[i]) {
		uintE CCid= CCrightMap[i];
		uint pos;
   		volatile uintE oldV, newV; 
    		do { 
	    		oldV = CCsrightCount[CCid]; newV = oldV +1;
			pos = oldV;
    		   } while(!CAS(&CCsrightCount[CCid],oldV,newV));
		CCsright[pos] = i;
	}
  }}
  auto degV = array_imap<uintT>(nv+1);
  auto shcSSgV = array_imap<uintE>(nv+1); 
  auto degH = array_imap<uintT>(nh+1+1+CCright);
  auto shcSSgH = array_imap<uintE>(nh+1+1+CCright); // one CC on the left - shortcut
    {parallel_for(long i=0;i<nv;i++) { 
	if(roots_LP_bool2[i] && roots_VP_bool2[i]) // a root on both left and right due to a deferred cross he
	{
	   uintE degree=SSg.V[i].getOutDegree(); 
	   uintE newDegree=0;
	   for(long j=0;j<degree;j++) {
		uintE hid =SSg.V[i].getOutNeighbor(j);
		if(FrontierV_P.isIn(hid)) {
			if(essentialH[hid]==1) {
				if(roots_VP[hid] == i) newDegree++;
			}
			else newDegree++;
		}
	   }
	   shcSSgV[i]=1;
	   degV[i] = newDegree+2;	
	}
	else if(roots_LP_bool2[i]) {
	   uintE degree=SSg.V[i].getOutDegree(); 
	   uintE newDegree=0;
	   for(long j=0;j<degree;j++) {
		uintE hid =SSg.V[i].getOutNeighbor(j);
		if(FrontierV_P.isIn(hid)) {
			if(essentialH[hid]==1) {
				if(roots_LP[hid] == i) newDegree++;
			}
			else newDegree++;
		}
	   }
	   shcSSgV[i]=1;
	   degV[i] = newDegree+1;
	}	
	else if(roots_VP_bool2[i]) {
	   uintE degree=SSg.V[i].getOutDegree(); 
	   uintE newDegree=0;
	   for(long j=0;j<degree;j++) {
		uintE hid =SSg.V[i].getOutNeighbor(j);
		if(FrontierV_P.isIn(hid)) {
			if(essentialH[hid]==1) {
				if(roots_VP[hid] == i) newDegree++;
			}
			else newDegree++;
		}
	   }
	   shcSSgV[i]=1;
	   degV[i] = newDegree+1;	
	}	
	else {
	   	shcSSgV[i]=0;
		degV[i]=0;
	    }
	
    }}
    {parallel_for(long i=0;i<nh;i++) { 
	shcSSgH[i]=0;
	degH[i]=0;
	if(FrontierV_P.isIn(i)){ //cross hyperedges
		shcSSgH[i]=1;
		uintE count=0;
		uintE rootV = roots_VP[i];
		uintE rootVL = roots_LP[i];
		if(rootVL<(UINT_E_MAX-1)) { // cross hyperedge that is lone always has a left root
			count++;
			if(rootV<(UINT_E_MAX-1)) { // cross hyperedge that is lone may have a right root
				count++;
			}
			degH[i]=count;
		}	
		else
		if(rootVL==(UINT_E_MAX-1)) { // cross hyperedge that is not lone
			uintE deg = SSg.H[i].getOutDegree();
			degH[i] = deg;  
		}
		else { degH[i]=0; shcSSgH[i]=0; cout<<"He in cross butnot being added..!!! "<<i<<endl;}
	}
	else {
		shcSSgH[i]=0;
		degH[i]=0;
	}
    }}
    {parallel_for(long i=nh;i<(nh+CCright);i++) {
	shcSSgH[i]=1;
	degH[i]=CCsrightCount2[i-nh];
    }}

    shcSSgH[nh+CCright]=1;
    degH[nh+CCright]=totalCrossL;
    degV[nv]=0; 
    shcSSgV[nv]=0;
    shcSSgH[nh+CCright+1]=0;
    degH[nh+CCright+1]=0;
    uintE nv_shc = pbbs::scan_add(shcSSgV, shcSSgV);
    uintE nh_shc = pbbs::scan_add(shcSSgH, shcSSgH);
    uintE mh_shc = pbbs::scan_add(degH, degH);
    uintE mv_shc = pbbs::scan_add(degV, degV);
    cout<<"nv= "<<nv_shc<<" nh= "<<nh_shc<<" mv= "<<mv_shc<<" mh= "<<mh_shc<<endl;
 
    symmetricVertex* v = newA(symmetricVertex,nv_shc+1);
    symmetricVertex* h = newA(symmetricVertex,nh_shc+1);
    uintE* edgesV = newA(uintE,mv_shc);
    uintE* edgesH = newA(uintE,mh_shc);
    {parallel_for(long i=0;i<nh;i++)  {
	if(FrontierV_P.isIn(i)) {  //cross hyperedges
		uintE hid = shcSSgH[i];
		uintE off = degH[i];
    		degH[i]=0;
		h[hid].setOutNeighbors(edgesH+off);
		uintE deg = SSg.H[i].getOutDegree();
		uintE rootV = roots_VP[i];
		uintE rootVL = roots_LP[i];
		if(rootVL<(UINT_E_MAX-1)) {  // lone cross
			uintE count = 1;
			edgesH[off] = rootVL;
			edgesH[off] = shcSSgV[rootVL];
			if(rootV<(UINT_E_MAX-1)){
				edgesH[off+1] = shcSSgV[rootV];
				count++;
			}
			h[hid].setOutDegree(count);
    			degH[i]=count;
		}
		else if (rootVL == UINT_E_MAX-1){ // cross that is not lone
		 	for(long j=0;j<deg;j++) {
	    		 	uintE vid =SSg.H[i].getOutNeighbor(j);
				edgesH[off+j] = shcSSgV[vid];
		 	}
			h[hid].setOutDegree(deg);
    			degH[i]=deg;
		}
	}
	else 
    		degH[i]=0;
    }}
// Shortcut edges
  {parallel_for(long i=0;i<CCright;i++) CCsrightCount[i]=CCsrightCount2[i];}
  CCsrightCount[CCright]=0;
  pbbs::scan_add(CCsrightCount, CCsrightCount);
  {parallel_for(long i=0;i<CCright;i++) {
	uintE deg = CCsrightCount2[i];
	uintE offset = CCsrightCount[i];
	uintE newHid = shcSSgH[i+nh];
	h[newHid].setOutDegree(deg);
	uintE off = degH[i+nh];
	h[newHid].setOutNeighbors(edgesH+off);
	for(long j=0;j<deg;j++) { 
	  	uintE vid = CCsright[offset+j];
		edgesH[off+j] = shcSSgV[vid];
	}
    	degH[nh+i]=deg;
    }}
// Shortcut on the left
{
	uintE newHid = shcSSgH[CCright+nh];
	uintE off = degH[CCright+nh];
	uintE deg = totalCrossL;
	h[newHid].setOutDegree(deg); 
	h[newHid].setOutNeighbors(edgesH+off);
	{parallel_for(long i=0;i<nv;i++) {
		if(roots_LP_bool2[i]) {
			uintE pos = roots_LP_ids[i];
			edgesH[off+pos] = shcSSgV[i];
		}
	}} 
    degH[nh+CCright]=deg;
}   
    degH[nh+CCright+1]=0;
    uintE mvCheckh = pbbs::scan_add(degH, degH);
    if(mvCheckh != mh_shc) cout<<"Error "<<mvCheckh<<" and "<< mh_shc<<endl;
  
// Vertices
    {parallel_for(long i=0;i<nv;i++) { 
	if(roots_LP_bool2[i] && roots_VP_bool2[i]) { 
		uintE vid=shcSSgV[i];
    		uintT off = degV[i];
		v[vid].setOutNeighbors(edgesV+off);				
	   	v[vid].setOutDegree(2);
		uintT degree = SSg.V[i].getOutDegree(); 
		uintT newDegree = 0;
	   	for(long j=0;j<degree;j++) {
			uintE hid =SSg.V[i].getOutNeighbor(j);
			if(FrontierV_P.isIn(hid)) {
				uintE newHid = shcSSgH[hid];
				if(essentialH[hid]==1) {
					if(roots_VP[hid]==i) {
						edgesV[off + newDegree] = newHid;
						newDegree++;
					}
				}
				else {
					edgesV[off + newDegree] = newHid;
						newDegree++;
				}
			}
	   	}
	   	degV[i] = newDegree + 2;	
	 	edgesV[off + newDegree] = shcSSgH[nh+CCrightMap[i]];  // shortcut on Right = CC id + nh mapped to new hyperedge id
	 	edgesV[off + newDegree + 1] = shcSSgH[nh+CCright];  // shortcut on left = single shortcut of left is after all shortcuts of right
	}
	else if(roots_LP_bool2[i] || roots_VP_bool2[i]) { 
		uintE vid=shcSSgV[i];
		uintT degree = SSg.V[i].getOutDegree(); 
		uintT newDegree = 0;
    		uintT off = degV[i];
		v[vid].setOutNeighbors(edgesV+off);				
	   	for(long j=0;j<degree;j++) {
			uintE hid =SSg.V[i].getOutNeighbor(j);
			if(FrontierV_P.isIn(hid)) {
				uintE newHid = shcSSgH[hid];
				if(essentialH[hid]==1) {
					if(roots_LP[hid]==i || roots_VP[hid]==i) {
						edgesV[off + newDegree] = newHid;
						newDegree++;
					}
				}
				else {
					edgesV[off + newDegree] = newHid;
						newDegree++;
				}
			}
	   	}
		if(roots_VP_bool2[i]) //right side
	 	  	edgesV[off + newDegree] = shcSSgH[nh+CCrightMap[i]];  // CC id + nh mapped to new hyperedge id
		else //left side
	 	  	edgesV[off + newDegree] = shcSSgH[nh+CCright];  // single shortcut of left is after all shortcuts of right
	   	v[vid].setOutDegree(newDegree+1);
	   	degV[i] = newDegree+1;	
	}	
	else degV[i]=0;
    }}
    degV[nv]=0;
    uintE mvCheck = pbbs::scan_add(degV, degV);
    if(mvCheck != mv_shc) cout<<"Error "<<mvCheck<<" and "<< mv_shc<<endl;
    v[nv_shc].setOutNeighbors(edgesV+mv_shc);
    h[nh_shc].setOutNeighbors(edgesH+mh_shc);
// resolve hyperedges in parition P
  HyperTree_P = newA(uintE,nh_shc);
  reverseMapH_P = newA(uintE,nh_shc);
  {parallel_for(long i=0;i<nh_shc;i++) {
	HyperTree_P[i]=1;
	reverseMapH_P[i] = UINT_E_MAX;
  }}
    {parallel_for(long i=0;i<nh;i++) { 
	if(FrontierV_P.isIn(i)) {  // cross hyperedges
		reverseMapH_P[shcSSgH[i]]=i;
	}
    }}
  nonShc = nh_shc - CCright - 1;
    Uncompressed_Memhypergraph<symmetricVertex>* mem2 =
      new Uncompressed_Memhypergraph<symmetricVertex>(v,h,nv_shc,mv_shc,nh_shc,mh_shc,edgesV,edgesH);
    return hypergraph<symmetricVertex>(v,h,nv_shc,mv_shc,nh_shc,mh_shc,mem2);
}



template <class vertex>
void pResolve(hypergraph<vertex>& GA, uintE nonSh, uintE* &essentialH, uintE* &essentialHFull, uintE* shcMap, uintE* contractMap) {
cout<<"starting essential using parallel resolution "<<endl;
#pragma omp parallel 
{
uintE nv=GA.nv, nh=GA.nh;
 uintE* ParentsVlocal = newA(uintE,nv);
 uintE* ParentsHlocal = newA(uintE,nh);
 uintE* FrontierVlocal = newA(uintE,nv);
 uintE* FrontierHlocal = newA(uintE,nh);
 uintE* TreeHlocal = newA(uintE,nh);
  {/*parallel_*/for(long i=0;i<nh;i++) {
	TreeHlocal[i] = 1; //HyperTree[i];
  }}
//#pragma omp for 
    #pragma omp for schedule(dynamic,256)
for(long id=0;id<nonSh;id++) {
  		{/*parallel_*/for(long i=0;i<nv;i++) ParentsVlocal[i] = UINT_E_MAX;}
  		{/*parallel_*/for(long i=0;i<nh;i++) ParentsHlocal[i] = UINT_E_MAX;}
		uintE countV=0;
		uintE countH=0;
		TreeHlocal[id]=0;
  			uintE deg = GA.H[id].getOutDegree();
  			uintE random = rand()%deg;
			long selected = GA.H[id].getOutNeighbor(random);
    			FrontierVlocal[countV++] = selected;
			ParentsVlocal[selected] = selected;
			while(1) {
				countH = 0;
  				{for(long i=0;i<countV;i++) {
				  uintE vId = FrontierVlocal[i];
				  uintE degV=GA.V[vId].getOutDegree();
				  {for(long x=0;x<degV;x++) {
					uintE hId = GA.V[vId].getOutNeighbor(x);
					if(TreeHlocal[hId]==1) {
						if(ParentsHlocal[hId] == UINT_E_MAX) {
							ParentsHlocal[hId] = vId; 	
							FrontierHlocal[countH++]=hId;
						}
					}
				  }}
				}}

    				if(countH == 0)  break;
				countV = 0;
  				{for(long i=0;i<countH;i++) {
				  uintE hId = FrontierHlocal[i];
				  uintE degH=GA.H[hId].getOutDegree();
				  {for(long x=0;x<degH;x++) {
				  	uintE vId = GA.H[hId].getOutNeighbor(x);
					if(ParentsVlocal[vId] == UINT_E_MAX) {
						ParentsVlocal[vId] = hId; 	
						FrontierVlocal[countV++]=vId;
				  	}
				  }}
				}}
    				if(countV == 0)  break;

 				bool missedBFS = false;
 				{for(long i=0;i<deg;i++) {
					if(ParentsVlocal[GA.H[id].getOutNeighbor(i)] == UINT_E_MAX) {
						missedBFS = true;
						break;
					}
 				}}
				if(missedBFS == false) break;

			} //while
 			bool missedBFS = false;
 			{for(long i=0;i<deg;i++) {
				if(ParentsVlocal[GA.H[id].getOutNeighbor(i)] == UINT_E_MAX) {
					missedBFS = true;
					break;
				}
 			}}
			uintE orgId = shcMap[id];
			if(missedBFS == true) {
				essentialH[orgId] = 1;
			}
		TreeHlocal[id]=1;
	  } //for	
   } //pragma
cout<<"Done"<<endl;

}

template <class vertex>
void usePartition(hypergraph<vertex>& SSg, uintE* &HyperTree, uintE* &essentialH, uintE* &ParentsV, uintE* &ParentsH, 
					uintE div, uintE* &countV, bool* &usedH, uintE &pd_deleted, uintE &crossHeChecked, bool isContract, 
					uintE* &HyperTreeFull=default_ptr, uintE* &essentialHFull=default_ptr, uintE* map=default_ptr) {
	uintE nv=SSg.nv, nh=SSg.nh, mh=SSg.mh;
  uintE CCround = 0;
  timer tPDp, tPDp3, tPDp4, tPDp4b;
  double ttPDp =0, ttPDp3=0, ttPDp4=0, ttPDp4b=0;
  double ttCC=0,ttPDCC=0;
	tPDp.start();
	uintE nextShc=0;
	uintE nextResolve=0;
	uintE* ParentsV_P=newA(uintE,nv);
	uintE* ParentsH_P=newA(uintE,nh);
  	uintE randomV = rand()%nv;
  	{parallel_for(long i=0;i<nv;i++) ParentsV_P[i] = UINT_E_MAX;}
  	{parallel_for(long i=0;i<nh;i++) {
		if(HyperTree[i] == 1) ParentsH_P[i] = UINT_E_MAX;
		else ParentsH_P[i] = UINT_E_MAX-1;
	}}
	ParentsV_P[randomV]=randomV;
    	vertexSubset FrontierV_P(nv, randomV);
	uintE sizeP = 0;
	uintE totalNonLone=0;
	uintE sizePhe = 0;
	uintE roundP=0;
  	ofstream outA1("Aux1.txt");
  	ofstream outA2("Aux2.txt");
	uintE times=0;
	uintE nv_tot=0, nv_max =0, nv_min = UINT_E_MAX;
	uintE nh_tot=0, nh_max =0, nh_min = UINT_E_MAX;
	uintE mh_tot=0, mh_max =0, mh_min = UINT_E_MAX;
        crossHeChecked=0;
	while(1) {
		sizeP +=FrontierV_P.size();
		cout<<"Round "<<roundP<<" vFrontier "<<FrontierV_P.size();
	   	hyperedgeSubset output = vertexProp(SSg, FrontierV_P, BFS_F(ParentsH_P));
		roundP++;
 	   	FrontierV_P.del();
  	   	FrontierV_P = output; //set new frontier
   		if(FrontierV_P.isEmpty()) break;
		cout<<"Expanded "<<sizeP<<" vertices ==>> "<<sizePhe<<" hyperedge in parition and "<<FrontierV_P.size()<<" hyperedges crossing the cut"<<endl;
    		FrontierV_P.addOther();	
		uintE* ptrF_S=0;
		uintE sizeFP=FrontierV_P.size();
		ptrF_S=FrontierV_P.getS();
 		auto essCurr = array_imap<uintE>(nh+1); 
  		auto essNonCurr = array_imap<uintE>(nh+1); 
  		{parallel_for(long i=0;i<=nh;i++) {
			essCurr[i]=0;
			essNonCurr[i]=0;
		}}
  		{parallel_for(long i=0;i<sizeFP;i++)  {
			uintE hid=ptrF_S[i];
			if(FrontierV_P.isIn(hid)) {
				if(essentialH[hid]==0) essNonCurr[hid]=1;
				essCurr[hid]=1;
			}
		}}
  		uintE countNon = pbbs::scan_add(essNonCurr, essNonCurr);
  		pbbs::scan_add(essCurr, essCurr);
		totalNonLone +=countNon;
  		uintE count = FrontierV_P.size() - countNon;
		cout<<" heFrontier "<<FrontierV_P.size()<<" non lone "<<countNon<<" div= "<<div<<endl;
		if(countNon==0) {}
		else if(countNon<20) {
			cout<<"Checking Here"<<endl;
  			{for(long i=0;i<nh;i++)  {
			   uintE hid=i;
			   if(FrontierV_P.isIn(hid) && HyperTree[hid]==1) {
				if(essentialH[hid]!=0) continue;
				crossHeChecked++;
				bool deleted = resolve(SSg, hid, ParentsV, ParentsH, essentialH, HyperTree, usedH, pd_deleted, countV, HyperTree, false); 
				if(deleted) {
					FrontierV_P.remove(hid);
					ParentsH_P[hid] = UINT_E_MAX-1;
				}
				else {
					essentialH[hid]=2;
				}
			   }
			}}
			cout<<"Deleted "<<pd_deleted<<endl;
		}	
		else if(countNon<div) {	
 			tPDp3.start();
  			uintE* HyperTree_P=0;
			uintE* reverseMapH_P=0;
 			uintE nonShc=0; 
 			hypergraph<symmetricVertex> shcSSg =  createShortcutHypergraph(SSg, ParentsV_P, ParentsH_P, essentialH, 
								HyperTree, FrontierV_P, sizeP, reverseMapH_P, HyperTree_P, 
								nonShc, false, FrontierV_P,ttPDCC);
			ttCC+=ttPDCC;
 			tPDp3.stop();
  			uintE nv_shc = shcSSg.nv;
  			uintE nh_shc = shcSSg.nh;
  			uintE mh_shc= shcSSg.mh;
			times++;
			nv_tot += nv_shc; nh_tot += nh_shc; mh_tot += mh_shc;
			if(nv_max < nv_shc) nv_max=nv_shc; if(nv_min> nv_shc) nv_min = nv_shc;
			if(nh_max < nh_shc) nh_max=nh_shc; if(nh_min> nh_shc) nh_min = nh_shc;
			if(mh_max < mh_shc) mh_max=mh_shc; if(mh_min> mh_shc) mh_min = mh_shc;
			uintE* ParentsV_shcSSg = newA(uintE,nv_shc);
  			uintE* ParentsH_shcSSg = newA(uintE,nh_shc);
 			tPDp4.start();
#ifdef parallelRes
			pResolve(shcSSg, nonShc, essentialH, essentialHFull, reverseMapH_P, map);
#endif
	 		tPDp4.stop();
 			tPDp4b.start();
  			{for(long j=0;j<nonShc;j++) {
				uintE id = j;
				uintE orgId = reverseMapH_P[id];
				if(essentialH[orgId]!=0) continue;
   				if(HyperTree[orgId]==1) {
					crossHeChecked++;
					bool deleted = resolve(shcSSg, id, ParentsV_shcSSg, ParentsH_shcSSg, essentialH, HyperTree_P, usedH, pd_deleted, countV, reverseMapH_P, true); 
					if(deleted) {
						HyperTree[orgId]=0;
						FrontierV_P.remove(orgId);
						ParentsH_P[orgId] = UINT_E_MAX-1;
					}
					else {
						essentialH[orgId]=2;
					}
    				}
			}}
	 		tPDp4b.stop();
		
			cout<<"Deleted "<<pd_deleted<<endl;
		}
		else 
		{
			uintE noChunk = ceil((float)countNon/(float)div);
			cout<<"Break into "<<noChunk<<" chunks of div="<<div<<endl;
			uintE* offsetsCh = newA(uintE, noChunk+1);
			uintE idChunk =1;
		 	offsetsCh[0] = 0;
  			{parallel_for(long i=0;i<nh;i++) {
				{for(long j=1;j<noChunk;j++) {
					if(essNonCurr[i]==j*div)  { offsetsCh[j]=i; break;}
				}}	
			}}  
			offsetsCh[noChunk] = nh;
			bool* expandH = newA(bool,nh);
  			{parallel_for(long i=0;i<nh;i++) { expandH[i]=false; }}
  			uintE expandHCount = 0;//pbbs::scan_add(expandHid, expandHid);
  			uintE expandHCountLone = 0;//pbbs::scan_add(expandHid, expandHid);
			for(uintE x=1;x<=noChunk;x++) {
				uintE offStart = offsetsCh[x-1];
				uintE offEnd = offsetsCh[x];
				{parallel_for(uintE k=offStart;k<offEnd;k++) {
					if(FrontierV_P.isIn(k) && HyperTree[k]==1) expandH[k]=true;
				}}
  				expandHCount = essCurr[offEnd] - essCurr[offStart];
  				expandHCountLone = essNonCurr[offEnd] - essNonCurr[offStart];
				cout<<"Formed a chunk ("<<x<<") of size "<<expandHCount<<" with non lone "<<expandHCountLone<<endl;
    				vertexSubset FrontierV_P_chunk(nh, /*count+*/expandHCount, expandH);
	 			tPDp3.start();
  				uintE* HyperTree_P=0;
				uintE* reverseMapH_P=0;
 				uintE nonShc=0; 
 				hypergraph<symmetricVertex> shcSSg =  createShortcutHypergraph(SSg, ParentsV_P, ParentsH_P, essentialH, 
								HyperTree, FrontierV_P_chunk, sizeP, reverseMapH_P, HyperTree_P, 
								nonShc, true, FrontierV_P,ttPDCC);
				ttCC+=ttPDCC;
 				tPDp3.stop();
				if(x==1 || x==(noChunk/2)) {			
					for(intE i=0;i<shcSSg.nh;i++){
						uintE deg = shcSSg.H[i].getOutDegree();
						for(intE j=0;j<deg-1;j++){
							uintE vid = shcSSg.H[i].getOutNeighbor(j);
							if(x==1) outA1<<vid<<"\t";
							else outA2<<vid<<"\t";
						}
						uintE vid = shcSSg.H[i].getOutNeighbor(deg-1);
						if(x==1) outA1<<vid<<"\n";
						else outA2<<vid<<"\n";
					}
			 	}	
	  			uintE nv_shc = shcSSg.nv;
  				uintE nh_shc = shcSSg.nh;
  				uintE mh_shc= shcSSg.mh;
				times++;
				nv_tot += nv_shc; nh_tot += nh_shc; mh_tot += mh_shc;
				if(nv_max < nv_shc) nv_max=nv_shc; if(nv_min> nv_shc) nv_min = nv_shc;
				if(nh_max < nh_shc) nh_max=nh_shc; if(nh_min> nh_shc) nh_min = nh_shc;
				if(mh_max < mh_shc) mh_max=mh_shc; if(mh_min> mh_shc) mh_min = mh_shc;
				uintE* ParentsV_shcSSg = newA(uintE,nv_shc);
  				uintE* ParentsH_shcSSg = newA(uintE,nh_shc);
  				{parallel_for(long i=0;i<nv_shc;i++) ParentsV_shcSSg[i]=UINT_E_MAX;}
  				{parallel_for(long i=0;i<nh_shc;i++) ParentsH_shcSSg[i]=UINT_E_MAX;}
 				tPDp4.start();
#ifdef parallelRes
				pResolve(shcSSg, nonShc, essentialH, essentialHFull, reverseMapH_P, map);
#endif
 				tPDp4.stop();
 				tPDp4b.start();
  				{for(long j=0;j<nonShc;j++) {
					uintE id = j;
					uintE orgId = reverseMapH_P[id];
					if(essentialH[orgId]!=0) continue;
   					if(HyperTree[orgId]==1) {
						crossHeChecked++;
						bool deleted = resolve(shcSSg, id, ParentsV_shcSSg, ParentsH_shcSSg, essentialH, 
									HyperTree_P, usedH, pd_deleted, countV, reverseMapH_P, true); 
						if(deleted) {
						HyperTree[orgId]=0;
						FrontierV_P.remove(orgId);
						ParentsH_P[orgId] = UINT_E_MAX-1;
						}
						else {
							essentialH[orgId]=2;
						}
    					}
				}}
		 		tPDp4b.stop();
				cout<<"Deleted "<<pd_deleted<<endl;
				expandH = newA(bool,nh);
  				{parallel_for(long i=0;i<nh;i++) {
					expandH[i]=false;
				}}
  				expandHCount = 0;//pbbs::scan_add(expandHid, expandHid);
  				expandHCountLone = 0;//pbbs::scan_add(expandHid, expandHid);

			}//for
		} //else
		sizePhe +=FrontierV_P.size();
		FrontierV_P.delSparse();
    		output = hyperedgeProp(SSg, FrontierV_P, BFS_F(ParentsV_P));
    		FrontierV_P.del();
    		FrontierV_P = output; //set new frontier
    		if(FrontierV_P.isEmpty()) break;
	} //while
	cout<<"Deleted before Post resolution "<<pd_deleted<<endl;
	timer t; 
	t.start();
	uintE prCount=0;
	uintE prDel=0;
  	{for(long j=0;j<nh;j++) {
		uintE id = j;
		if(essentialH[id]!=0) continue;
	   	if(HyperTree[id]==1) { 
			prCount++;
			crossHeChecked++;
			bool deleted = resolve(SSg, id, ParentsV, ParentsH, essentialH, HyperTree, usedH, pd_deleted, countV, HyperTree, false); 
			if(deleted) { cout<<" Deleted extra "<<id<<endl; prDel++;}
			}		
   	}}
	t.stop();
	tPDp.stop();
	cout<<"Out of "<<prCount<<" checked and extra deleted "<<prDel<<" || Total Deleted after Post resolution"<<pd_deleted<<endl;
	cout<<"Post Resolution took "<<t.total()<<endl;
	cout<<"Finally resolved "<<crossHeChecked<<endl;
	ttPDp=tPDp.total();
	ttPDp3=tPDp3.total();
	ttPDp4=tPDp4.total();
	ttPDp4b=tPDp4b.total();
  	ofstream out("useP.csv", ofstream::app);
  	out<<getWorkers()<<","<<nv<<","<<nh<<","<<mh;
	out<<","<<nv_min<<","<<nv_max<<","<<nv_tot<<",";
  	out<<","<<nh_min<<","<<nh_max<<","<<nh_tot<<",";
  	out<<","<<mh_min<<","<<mh_max<<","<<mh_tot<<","<<times;
  	out<<","<<ttPDp3<<","<<ttPDp4<<","<<ttPDp4b<<","<<ttPDp<<","<<ttCC<<","<<div<<endl;	
}

template <class vertex>
void Compute(hypergraph<vertex>& GA, commandLine P) {
  timer t, t1, t1a, t2, t3, t3a, t4, t5, t6, t6a, t7, t8;
  long nv = GA.nv, nh = GA.nh;
  uintE isolated=0;
  {for(long i=0;i<nv;i++) {
	if(GA.V[i].getOutDegree() == 0) 
		isolated++;
  }}
  uintE* essentialGA = newA(uintE,nh);
  {parallel_for(long i=0;i<nh;i++) essentialGA[i]=0;}
  {parallel_for(long i=0;i<nv;i++) {
		uintE deg=GA.V[i].getOutDegree();
		if(deg==1) {
			uintE id = GA.V[i].getOutNeighbor(0); 
			essentialGA[id]=1;
		}
  }}
  uintE loneGA=0;
  {for(long i=0;i<nh;i++) {
		if(essentialGA[i]==1) loneGA++;
  }}
  t.start();
  double tt=0;
  double tt1=0, tt1a=0, tt2=0, tt3=0, tt3a=0, tt4=0, tt5=0, tt6=0, tt6a=0, tt7=0, tt8=0;
  long start = P.getOptionLongValue("-r",0);
  int num_threads = getWorkers();
  uintE multiTimes = 0;
  cout<<"Num threads is "<<num_threads<<endl;
  //creates Parents array, initialized to all -1, except for start
  uintE* ParentsV = newA(uintE,nv);
  uintE* ParentsH = newA(uintE,nh);
  uintE* topEdgesCount = newA(uintE,num_threads);
  uintE* topEdges = newA(uintE,nh/2); //ToDo - dynamic grow array
  uintE* topEdgesID = newA(uintE,nh/2);
  uintE* topEdges2 = newA(uintE,nh/2);
  auto treeH = array_imap<uintE>(nh+1);
  auto degH = array_imap<uintT>(nh+1);
  auto degV = array_imap<uintT>(nv+1);
  auto starts = array_imap<uintE>(num_threads+1);
  auto startsCC = array_imap<uintE>(num_threads+1);
  uintE* edgeCard = newA(uintE,nh);
  bool* HyperTree = newA(bool,nh);
  uintE totalCC=0;
  uintE* CCsVmapping= newA(uintE,nv);
  t1.start();
  uintE* IDsV = findCC(GA, totalCC,  CCsVmapping);//, CCsVmappingRe);
  auto countCC = array_imap<uintE>(totalCC);
  auto randomCC = array_imap<uintE>(totalCC);

  uintE numStart = totalCC+(num_threads*multiTimes);
  uintE* pickedCC= newA(uintE, numStart);
  uintE* pickedCCPD= newA(uintE, numStart);
  uintE* pickedCCPDh= newA(uintE, numStart);
  uintE* CCs = newA(uintE,totalCC);
  uintE* degreeH = newA(uintE,nh);

  {parallel_for(long i=0;i<totalCC;i++) {countCC[i] = 0; pickedCC[i] = UINT_E_MAX;}}
  {parallel_for(long i=0;i<nv;i++) ParentsV[i] = UINT_E_MAX;}
  {parallel_for(long i=0;i<nh;i++) {
	ParentsH[i] = UINT_E_MAX;
	degreeH[i] = edgeCard[i] = GA.H[i].getOutDegree();
        
  }}
  long visited=0;
  long unvisited=nv;
  uintE round = 0;
  uintE p = 90;
{
    uintE value = nh / num_threads;
    uintE multiple =  32;
    uintE m = ((value + multiple - 1) / multiple) * multiple;
    for (int i = 0; i < num_threads; ++i) {
        int start = i * m;
        int end = (i+1)*m;
        if(nh < end) 
		end = nh;
        starts[i] = start;

        if (end == nh) {
            for (int j = i + 1; j <= num_threads; ++j)
                starts[j] = nh;
            break;
        }
    }
    starts[num_threads] = nh;
}
{
    uintE multiple =  32;
    uintE valueCC = totalCC / num_threads;
    uintE mCC = ((valueCC + multiple - 1) / multiple) * multiple;
    for (int i = 0; i < num_threads; ++i) {
        int start = i * mCC;
        int end = (i+1)*mCC;
        if(totalCC < end) 
		end = totalCC;
        startsCC[i] = start;

        if (end == totalCC) {
            for (int j = i + 1; j <= num_threads; ++j)
                startsCC[j] = totalCC;
            break;
        }
    }
    startsCC[num_threads] = totalCC;
}
#pragma omp parallel
{
    uintE tid = omp_get_thread_num();
    uintE CCF = startsCC[tid];
    uintE CCL = startsCC[tid+1];
    {for(long i=0;i<nv;i++) { 
	uintE CC = IDsV[i];
        uintE CCmap = CCsVmapping[CC];
        if(CCmap>=CCF && CCmap<CCL) {
   		volatile uintE oldV, newV; 
	    	oldV = countCC[CCmap]; newV = oldV +1;
	    	countCC[CCmap] = newV;

	}
    }}
}
#pragma omp parallel
{
    uintE tid = omp_get_thread_num();
    uintE CCF = startsCC[tid];
    uintE CCL = startsCC[tid+1];
    {for(long i=CCF;i<CCL;i++) {
    	randomCC[i] = rand() % countCC[i];
	countCC[i] = 0;
    }} 
    {for(long i=0;i<nv;i++) { 
	uintE CC = CCsVmapping[IDsV[i]];
        if(CC>=CCF && CC<CCL) {
                if(countCC[CC] == randomCC[CC]) {
			pickedCC[CC] = i;
			pickedCCPD[CC] = i;
		}
   		volatile uintE oldV, newV; 
	    	oldV = countCC[CC]; newV = oldV +1;
	    	countCC[CC] = newV;
	}
    }}
    	 
    for(uintE times=0;times<multiTimes;times++) {
    	long random_v;
    	random_v = rand() % nv;
   	pickedCC[totalCC+(tid*multiTimes + times)] = random_v;
    }
}
   start = UINT_E_MAX;
   round++;
   {parallel_for(long i=0;i<numStart;i++)   ParentsV[pickedCC[i]] = pickedCC[i]; } 
   tt1=t1.stop();
   vertexSubset Frontier(nv,numStart,pickedCC); //creates initial frontier
while(1) {
    hyperedgeSubset output = vertexProp(GA, Frontier, BFS_F(ParentsH));
    Frontier.del();
    Frontier = output; //set new frontier
    if(Frontier.isEmpty()) break;
    output = hyperedgeProp(GA, Frontier, BFS_F(ParentsV));
    Frontier.del();
    Frontier = output; //set new frontier
    if(Frontier.isEmpty()) break;
}
Frontier.del();

    t8.start();
// Create SSg
    {parallel_for(long i=0;i<nh;i++) { 
	treeH[i] = 0; 
	degH[i]=0;
	HyperTree[i] = false;
    }}
	treeH[nh] = 0; 
	degH[nh]=0;
    {parallel_for(long i=0;i<nv;i++) {
	uintE pV = ParentsV[i];
	degV[i]=0;
	if(pV!=UINT_E_MAX){
		if(HyperTree[pV]==false)
			HyperTree[pV]=true;
	}
    }}
	degV[nv]=0;

    {parallel_for(long i=0;i<nh;i++) if(HyperTree[i] == true)  treeH[i] = 1;}
    uintE nh2 = pbbs::scan_add(treeH, treeH);
    uintE nv2 = nv;
    {parallel_for(long i=0;i<nh;i++)  {
	if(HyperTree[i] == true) {
		 uintE hid = treeH[i];
    		 uintT degree = GA.H[i].getOutDegree();
		 degH[hid] = degree;
	}
    }}
    uintE mh2 = pbbs::scan_add(degH, degH);
    uintE mv2 = mh2;
    cout<<"nv= "<<nv2<<" nh= "<<nh2<<" mv= "<<mv2<<" mh= "<<mh2<<endl;
    symmetricVertex* v = newA(symmetricVertex,nv2+1);
    symmetricVertex* h = newA(symmetricVertex,nh2+1);
    uintE* edgesV = newA(uintE,mv2);
    uintE* edgesH = newA(uintE,mh2);
    {parallel_for(long i=0;i<nh;i++)  {
	if(HyperTree[i] == true) {
		 uintE hid = treeH[i];
    		 uintT off = degH[hid];
		 uintT degree = GA.H[i].getOutDegree(); 
		 h[hid].setOutDegree(degree);
	         h[hid].setOutNeighbors(edgesH+off);
		 for(long j=0;j<degree;j++) {
	    		 uintE vid =GA.H[i].getOutNeighbor(j);
			 edgesH[off + j] = vid;
		 }
	}
    }}
    {parallel_for(long i=0;i<nv;i++)  {
		 uintT degree = GA.V[i].getOutDegree(); 
		 uintT newDegree = 0;
		 for(long j=0;j<degree;j++) {
	    		 uintE hid =GA.V[i].getOutNeighbor(j);
			 if(HyperTree[hid] == true) newDegree++;
		 }
		 degV[i] = newDegree;	
		 v[i].setOutDegree(newDegree);
    }}
    uintE mvCheck = pbbs::scan_add(degV, degV);
    if(mvCheck != mv2) cout<<"Error "<<mvCheck<<" and "<< mv2<<endl;
    {parallel_for(long i=0;i<nv;i++)  {
		 uintT degree = GA.V[i].getOutDegree(); 
		 uintT newDegree = 0;
    		 uintT off = degV[i];
		 for(long j=0;j<degree;j++) {
	    		 uintE hid =GA.V[i].getOutNeighbor(j);
			 if(HyperTree[hid] == true) {
				uintE newHid = treeH(hid);
				edgesV[off + newDegree] = newHid;
				newDegree++;
			 }
		 }
		 v[i].setOutNeighbors(edgesV+off);				
    }}
     
    v[nv2].setOutNeighbors(edgesV+mv2);
    h[nh2].setOutNeighbors(edgesH+mh2);
    Uncompressed_Memhypergraph<symmetricVertex>* mem =
      new Uncompressed_Memhypergraph<symmetricVertex>(v,h,nv2,mv2,nh2,mh2,edgesV,edgesH);
    hypergraph<symmetricVertex> SSg = hypergraph<symmetricVertex>(v,h,nv2,mv2,nh2,mh2,mem);
    tt8 = t8.stop();
    tt = t.stop();
    visited = 0;
    unvisited = 0;
    {parallel_for(long i=0;i<nh;i++) 	HyperTree[i] = false;}
    for(long i=0;i<nv;i++) {
	if(ParentsV[i]!=UINT_E_MAX){
		visited++;
		HyperTree[ParentsV[i]]=true;
	}
	else
		unvisited++;
    }
    long count=0;
    long sum=0;
    {for(long i=0;i<nh;i++) {
   	if(HyperTree[i]==true) {
		count++;
		sum += GA.H[i].getOutDegree();
	}
    }}  
  cout<<"Writing to file"<<endl;
  ofstream out("SSgRuns.csv", ofstream::app);
  out << num_threads<<","<<p<<"startRandomCC_multi"<<multiTimes<<"s,"<<nv<<","<<nh<<","<<isolated<<","<<visited<<","<<unvisited<<","<<count<<","<<sum<<","<<tt<<","<<round<<endl;
  tt1 = t1.total();
  tt1a = t1a.total();
  tt2 = t2.total();
  tt3 = t3.total();
  tt3a = t3a.total();
  tt4 = t4.total();
  tt5 = t5.total();
  tt6 = t6.total();
  tt6a = t6a.total();
  tt7 = t7.total();
  tt8 = t8.total();
  ofstream outFile("SSgtime.csv", ofstream::app);
  outFile <<num_threads<<","<<p<<"startRandomCC_multi"<<multiTimes<<"s,"<<tt1<<","<<tt1a<<","<<tt2<<",";
  outFile <<tt3<<","<<tt3a<<","<<tt4<<","<<tt5<<","<<tt6<<","<<tt6a<<","<<tt7<<","<<tt8<<","<<tt<<endl;
  
  cout<<"BFS || Trying to Free memory"<<endl;
/*
  free(ParentsV); free(ParentsH); 
  free(topEdgesCount);
  free(topEdges);
  free(topEdgesID);
  free(topEdges2);
  free(edgeCard);
  free(HyperTree);
  free(IDsV);
  free(CCs);
*/  ParentsV = ParentsH = topEdgesCount = topEdges = topEdgesID = topEdges2 = edgeCard = 0;
// find minimal
  {
  long nv = SSg.nv, nh = SSg.nh, mh = SSg.mh, avgV = mh/nv;
  int num_threads = getWorkers();
//  cout<<"Num threads is "<<num_threads<<endl;
timer tPD, tPD1, tPD2, tPD2a, tPD2b, tPD3, tPD3a, tPD3b, tPD3c, tPD3d1, tPD3d2, tPD3e, tPD4;
timer tPD4a, tPD4b;
double ttPD=0, ttPD1=0, ttPD2=0, ttPD2a=0, ttPD2b=0, ttPD3=0, ttPD3a=0, ttPD3b=0, ttPD3c=0, ttPD3d1=0, ttPD3d2=0, ttPD3e=0, ttPD4=0;
double ttPD4a=0,ttPD4b=0;
  //creates Parents array, initialized to all -1, except for start
  uintE* HyperTree = newA(uintE,nh);
  uintE* ParentsV = newA(uintE,nv);
  uintE* ParentsH = newA(uintE,nh);
  uintE* essentialH = newA(uintE, nh);
  cout<<"Post Delete || TotalCC "<<totalCC<<endl;
  uintE numStart = totalCC;
  bool* usedH = newA(bool,nh);

  uintE* countV = newA(uintE,nv);
  {parallel_for(long i=0;i<nv;i++) {
	ParentsV[i] = UINT_E_MAX;
	countV[i]=0;
   }}
  {parallel_for(long i=0;i<nh;i++) {
	ParentsH[i] = UINT_E_MAX; 
	HyperTree[i]=1;
	essentialH[i]=0;
	usedH[i]=false;
  }}
uintE pd_unvisited=0;
uintE pd_visited=0;
uintE pd_deleted=0;
long pd_deleted_sum=0;
  cout<<"Starting Post Delete"<<endl;
  uintE oops = 0;
  uintE crossHeChecked=0;
  uintE foundPre2more=0;
uintE kept=0;
  uintE div=500;
	double ln_nh=log(nh+1);
	double ln_mh=log(mh+1);
	int val=(((double)ln_nh*1506.75) + ((double)ln_mh*89.51) - 15299.09);
  	timer tPDp1, tPDp2, tPDp3, tPDp4, tPDp5;
	double  ttPDp1=0, ttPDp2=0, ttPDp3=0, ttPDp4=0, ttPDp5=0;

  tPD.start();

  count=0;
#if defined(partition)

  tPDp5.start();
  usePartition(SSg, HyperTree, essentialH, ParentsV, ParentsH, div, countV, usedH, pd_deleted, crossHeChecked, false);
  tPDp5.stop();
#else
  tPDp5.start();
  pd_deleted=0;
  uintE checked=0;
  	{for(long j=0;j<nh;j++) {
		uintE id = j;
		if(essentialH[id]!=0) continue;
   		if(HyperTree[id]==1) { 
			checked++;
			resolve(SSg, id, ParentsV, ParentsH, essentialH, HyperTree, usedH, pd_deleted, countV, HyperTree, false); 
		}
  	}}
  tPDp5.stop();
  cout<<"Checked "<<checked<<" and deleted "<<pd_deleted<<endl;
#endif
  ttPD4 = tPD4.stop();
  ttPD4=tPD4.total();
  ttPDp1=tPDp1.total();
  ttPDp2=tPDp2.total();
  ttPDp3=tPDp3.total();
  ttPDp4=tPDp4.total();
  ttPDp5=tPDp5.total();
  cout<<" Time to resolve hyperedges in partition without scheme "<<ttPD3<<" and with scheme"<<ttPD4<<endl;
  ttPD=tPD.total();
  ttPD3=tPD3.total();
  ttPD3a=tPD3a.total();
  ttPD3b=tPD3b.total();
  ttPD3c=tPD3c.total();
  ttPD3d1=tPD3d1.total();
  ttPD3d2=tPD3d2.total();
  ttPD3e=tPD3e.total();

  uintE pd_count=0;
  long pd_sum=0;
  bool *HyperTreebool = newA(bool, nh);
  {parallel_for(long i=0;i<nh;i++) HyperTreebool[i] = false;}
  {for(long i=0;i<nh;i++) {
  	if(HyperTree[i]==1) {
		pd_count++;
		pd_sum += degreeH[i];
		HyperTreebool[i]=true;
	}
  }}  
//Check
uintE totalEss=0;
uintE totalOther=0;
{
  	{parallel_for(long i=0;i<nv;i++) ParentsV[i] = UINT_E_MAX;}
	hyperedgeSubset Frontier(nh, HyperTreebool);
    	vertexSubset output = hyperedgeProp(SSg, Frontier, BFS_F(ParentsV));
  	pd_visited=0;
  	pd_unvisited=0;
	  {/*parallel_*/for(long i=0;i<nv;i++) {
	if(ParentsV[i]!=UINT_E_MAX){
		pd_visited++;
	}
	else
		pd_unvisited++;
  	}}
	output.del();
}
  cout<<" Total essential "<<(float)totalEss/(float)kept<<" and totalOther "<<(float)totalOther/(float)kept<<endl;
  cout<<"Writing to file"<<endl;

  cout <<"Run for PDBFSPpR"<<div<<","<<nv<<","<<nh<<","<<mh<<endl;
  ofstream out("HyperTree.csv", ofstream::app);
  out << num_threads<<",PDBFSPpR"<<div<<","<<nv<<","<<nh<<","<<mh;
  out <<","<<crossHeChecked<<","<<pd_visited<<","<<pd_unvisited<<","<<pd_count<<","<<pd_sum;
  out<<","<<tt<<","<<tt8<<","<<ttPD2a<<","<<ttPD1<<",";
  out <<ttPD2<<","<<ttPDp5<<","<<ttPD;
#ifdef partition
  out<<","<<div;
#endif
  out<<endl;

  ofstream outSH("SH.txt");
  {for(long i=0;i<nh;i++) {
  	if(HyperTree[i]==1) {
		uintE deg=SSg.H[i].getOutDegree();
		for(uintE j=0;j<deg;j++) {
			uintE vid = SSg.H[i].getOutNeighbor(j);
			outSH<<vid<<"\t";
		}
		outSH<<endl;
	}
  }}

  cout<<"Post Delete || Trying to Free memory"<<endl;

  free(ParentsV); 
  free(ParentsH); 
  free(pickedCC);
  free(usedH);
  free(countV);
  }
}
