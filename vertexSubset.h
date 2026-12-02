#pragma once

#include <functional>
#include <limits>

#include "index_map.h"
#include "maybe.h"
#include "sequence.h"

using namespace std;

template <class data>
struct vertexSubsetData {
  using S = tuple<uintE, data>;
  using D = tuple<bool, data>;

  // An empty vertex set.
  vertexSubsetData(size_t _n) : n(_n), m(0), d(NULL), s(NULL), isDense(0) { }

  // A vertexSubset from array of vertex indices.
  vertexSubsetData(long _n, long _m, S* indices)
  : n(_n), m(_m), s(indices), d(NULL), isDense(0) { }

  // A vertexSubset from boolean array giving number of true values.
  vertexSubsetData(long _n, long _m, D* _d)
  : n(_n), m(_m), s(NULL), d(_d), isDense(1) { }

  // A vertexSubset from boolean array giving number of true values. Calculate
  // number of nonzeros and store in m.
  vertexSubsetData(long _n, D* _d)
  : n(_n), s(NULL), d(_d), isDense(1) {
    auto d_map = make_in_imap<size_t>(n, [&] (size_t i) { return (size_t)get<0>(_d[i]); });
    m = pbbs::reduce_add(d_map);
  }

  vertexSubsetData()
  : n(0), m(0), s(NULL), d(NULL), isDense(0) { }

  void del() {
    if (d != NULL) {free(d); d=NULL;}
    if (s != NULL) {free(s); s=NULL;}
  }

  // Sparse
  inline uintE& vtx(const uintE& i) const { return std::get<0>(s[i]); }
  inline data& vtxData(const uintE& i) const { return std::get<1>(s[i]); }
  inline tuple<uintE, data> vtxAndData(const uintE& i) const { return s[i]; }

  // Dense
  inline bool isIn(const uintE& v) const { return std::get<0>(d[v]); }
  inline data& ithData(const uintE& v) const { return std::get<1>(d[v]); }

  // Returns (uintE) -> Maybe<tuple<vertex, vertex-data>>.
  auto get_fn_repr() const {
    std::function<Maybe<tuple<uintE, data>>(const uintE&)> fn;
    if (isDense) {
      fn = [&] (const uintE& v) -> Maybe<tuple<uintE, data>> {
        auto ret = Maybe<tuple<uintE, data>>(make_tuple(v, std::get<1>(d[v])));
        ret.exists = std::get<0>(d[v]);
        return ret;
      };
    } else {
      fn = [&] (const uintE& i) -> Maybe<tuple<uintE, data>> {
        return Maybe<tuple<uintE, data>>(s[i]);
      };
    }
    return fn;
  }

  long size() const { return m; }
  long numVertices() const { return n; }

  long numRows() const { return n; }
  long numNonzeros() const { return m; }

  bool isEmpty() const { return m==0; }
  bool dense() const { return isDense; }

  void toSparse() {
    if (s == NULL && m > 0) {
      auto f = make_in_imap<D>(n, [&] (size_t i) -> tuple<bool, data> { return d[i]; });
      auto out = pbbs::pack_index_and_data<uintE, data>(f, n);
      out.alloc = false;
      s = out.s;
      if (out.size() != m) {
        cout << "bad stored value of m" << endl;
        abort();
      }
    }
    isDense = false;
  }

  // Convert to dense but keep sparse representation if it exists.
  void toDense() {
    if (d == NULL) {
//      cout<<"d is null"<<endl;
      d = newA(D, n);
//    	cout<<"Allocated "<<d<<" of size "<<n<<endl;
      {parallel_for(long i=0;i<n;i++) std::get<0>(d[i]) = false;}
      {parallel_for(long i=0;i<m;i++)
        d[std::get<0>(s[i])] = make_tuple(true, std::get<1>(s[i]));}
    }
    isDense = true;
  }

  S* s;
  D* d;
  size_t n, m;
  bool isDense;
};

// Specialized version where data = pbbs::empty.
template <>
struct vertexSubsetData<pbbs::empty> {
  using S = uintE;

  // An empty vertex set.
  vertexSubsetData<pbbs::empty>(size_t _n) : n(_n), m(0), d(NULL), s(NULL), isDense(0) {}

  // A vertexSubset with a single vertex.
  vertexSubsetData<pbbs::empty>(long _n, uintE v)
  : n(_n), m(1), d(NULL), isDense(0) {
    s = newA(uintE, 1);
//    	cout<<"Allocated "<<s<<" of size "<<1<<endl;
    s[0] = v;
  }

  // A vertexSubset from array of vertex indices.
  vertexSubsetData<pbbs::empty>(long _n, long _m, S* indices)
  : n(_n), m(_m), s(indices), d(NULL), isDense(0) {}

  // A vertexSubset from array of vertex indices.
  vertexSubsetData<pbbs::empty>(long _n, long _m, tuple<uintE, pbbs::empty>* indices)
  : n(_n), m(_m), s((uintE*)indices), d(NULL), isDense(0) {}

  // A vertexSubset from boolean array giving number of true values.
  vertexSubsetData<pbbs::empty>(long _n, long _m, bool* _d)
  : n(_n), m(_m), s(NULL), d(_d), isDense(1)  {}

  // A vertexSubset from boolean array giving number of true values. Calculate
  // number of nonzeros and store in m.
  vertexSubsetData<pbbs::empty>(long _n, bool* _d)
  : n(_n), s(NULL), d(_d), isDense(1) {
    auto d_map = make_in_imap<size_t>(n, [&] (size_t i) { return _d[i]; });
    auto f = [&] (size_t i, size_t j) { return i + j; };
    m = pbbs::reduce(d_map, f);
  }

  // A vertexSubset from boolean array giving number of true values. Calculate
  // number of nonzeros and store in m.
 vertexSubsetData<pbbs::empty>(long _n, tuple<bool, pbbs::empty>* _d)
  : n(_n), s(NULL), d((bool*)_d), isDense(1)  {
    auto d_map = make_in_imap<size_t>(n, [&] (size_t i) { return get<0>(_d[i]); });
    auto f = [&] (size_t i, size_t j) { return i + j; };
    m = pbbs::reduce(d_map, f);
  }

  void del() {
    if (d != NULL) {free(d); d=NULL;}
    if (s != NULL) {free(s); s=NULL;}
  }

  // Sparse
  inline uintE& vtx(const uintE& i) const { return s[i]; }
  inline pbbs::empty vtxData(const uintE& i) const { return pbbs::empty(); }
  inline tuple<uintE, pbbs::empty> vtxAndData(const uintE& i) const { return make_tuple(s[i], pbbs::empty()); }

  // Dense
  inline bool isIn(const uintE& v) const { return d[v]; }
  inline pbbs::empty ithData(const uintE& v) const { return pbbs::empty(); }

  // Returns (uintE) -> Maybe<tuple<vertex, vertex-data>>.
  auto get_fn_repr() const {
    std::function<Maybe<tuple<uintE, pbbs::empty>>(const uintE&)> fn;
    if (isDense) {
      fn = [&] (const uintE& v) -> Maybe<tuple<uintE, pbbs::empty>> {
        auto ret = Maybe<tuple<uintE, pbbs::empty>>(make_tuple(v, pbbs::empty()));
        ret.exists = d[v];
        return ret;
      };
    } else {
      fn = [&] (const uintE& i) -> Maybe<tuple<uintE, pbbs::empty>> {
        return Maybe<tuple<uintE, pbbs::empty>>(make_tuple(s[i], pbbs::empty()));
      };
    }
    return fn;
  }

  long size() { return m; }
  long numVertices() { return n; }

  long numRows() { return n; }
  long numNonzeros() { return m; }

  bool isEmpty() { return m==0; }
  bool dense() { return isDense; }

  void toSparse() {
    if (s == NULL && m > 0) {
      auto _d = d;
      auto f = [&] (size_t i) { return _d[i]; };
      auto f_in = make_in_imap<bool>(n, f);
      auto out = pbbs::pack_index<uintE>(f_in);
      out.alloc = false;
      s = out.s;
      if (out.size() != m) {
        cout << "bad stored value of m" << endl;
        cout << "out.size = " << out.size() << " m = " << m << " n = " << n << endl;
        abort();
      }
    }
    
    isDense = false;
  }

  // Converts to dense but keeps sparse representation if it exists.
  void toDense() {
    if (d == NULL) {
      d = newA(bool,n);
      {parallel_for(long i=0;i<n;i++) d[i] = 0;}
      {parallel_for(long i=0;i<m;i++) d[s[i]] = 1;}
    }
    isDense = true;
    auto d_map = make_in_imap<size_t>(n, [&] (size_t i) { return d[i]; });
    auto f = [&] (size_t i, size_t j) { return i + j; };
    m = pbbs::reduce(d_map, f);
  }
  void addToSubset(vertexSubsetData<pbbs::empty> newVS) {
      auto nextBool = array_imap<uintT>(n+1);
      parallel_for(long i=0;i<n;i++) { nextBool[i] = newVS.d[i];}
      nextBool[n]=0;
      uintE nextCount = pbbs::scan_add(nextBool, nextBool);
 
      {parallel_for(long i=0;i<n;i++) {
         if(newVS.d[i] == 1)
            s[m+nextBool[i]] = i;
      }}
      m += newVS.m;
      
  }
  void addToSubset(vertexSubsetData<pbbs::empty> newVS, size_t numVS) { 
      {parallel_for(long i=0;i<numVS;i++) {
	s[m+i] = newVS.s[i];
      }}
    m +=numVS;
  }
  void copyFrom(vertexSubsetData<pbbs::empty> newVS) { 
      {parallel_for(long i=0;i<n;i++) {
	 d[i] = newVS.d[i] ;
      }}
    m = newVS.m;
  }
  void remFromSubset(vertexSubsetData<pbbs::empty> newVS) { 
      {parallel_for(long i=0;i<n;i++) {
	  if(newVS.d[i]) d[i] = 0;
      }}

    auto d_map = make_in_imap<size_t>(n, [&] (size_t i) { return d[i]; });
    auto f = [&] (size_t i, size_t j) { return i + j; };
    m = pbbs::reduce(d_map, f);
  }
  void remFromSubset(vertexSubsetData<pbbs::empty> newVS,size_t numVS) { 
      {parallel_for(long i=0;i<numVS;i++) {
	  d[newVS.s[i]] = 0;
      }}
    m -=numVS;
  }
  void remZeros(uintE* card) {
      auto nextBool = array_imap<uintT>(m+1);
      auto nextBoolID = array_imap<uintT>(m+1);
      parallel_for(long i=0;i<=m;i++) { nextBool[i] = 0; }
      parallel_for(long i=0;i<m;i++) { 
	nextBoolID[i] = s[i]; 
	if(card[s[i]]>0) {
		nextBool[i] = 1; 
	}
      }
      uintE nextCount = pbbs::scan_add(nextBool, nextBool);
 
      {parallel_for(long i=0;i<m;i++) {
	if(card[nextBoolID[i]]>0) { s[nextBool[i]] = nextBoolID[i];}
      }}
      m = nextCount;
  }
  void remFromDenseSparse(uintE* remVS,size_t numVS) {   
      uintE id = m-1;
      uintE count = 0;
      {for(long i=numVS-1;i>=0;i--) {
	if(remVS[i] >= (m-numVS)) count++;
        else break;
      }}
      {for(long i=0;i<count;i++) {
          uintE j = (numVS -1) - i;
	  s[remVS[j]] = s[id-i];
      }}
      
      {parallel_for(long i= count;i<numVS;i++) {
	  s[remVS[(numVS-1)-i]] = s[id-i];
      }}
      m -=numVS;
  }
  inline uintE vtxDenseSparse(const uintE& i) { return s[i]; }
  void toDenseSparse() {
      m=0;
      auto temp = s;
      s = newA(uintE,n);
      {parallel_for(long i=0;i<n;i++) s[i] = 0;}
    isDense = true;
    if (temp != NULL) free(temp);
  }
   bool* getD() {return d;}
   uintE* getS() {return s;}
   void setSize(uintE new_m) {m=new_m;}
   void add(uintE i) {if(d[i]==0) {d[i]=1; m++;}}
   void remove(uintE i) {
	if(d[i]==1){
		d[i]=0; 
		m--;
	}
   }
    void delSparse() { if(s!=NULL) { free(s); s= NULL;}}
   void addOther() {
	if(isDense) 	toSparse();
	else 		toDense();
	isDense=true;
   }

  S* s;
  bool* d;
  size_t n, m;
  bool isDense;
};

using vertexSubset = vertexSubsetData<pbbs::empty>;
