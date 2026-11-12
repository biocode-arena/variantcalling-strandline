#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace std;
static constexpr double LN10 = 2.302585092994046;
static uint32_t u32(const unsigned char* p) { uint32_t x; memcpy(&x,p,4); return x; }
static int32_t i32(const unsigned char* p) { return int32_t(u32(p)); }
static int basecode(char b) { switch(b) {case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return 4;} }
static uint64_t hashname(const unsigned char* p,int n) {
    uint64_t x=1469598103934665603ULL;
    for(int i=0;i<n && p[i];i++) { x^=p[i]; x*=1099511628211ULL; }
    return x;
}

struct Variant {
    int pos;
    string ref,alt;
    bool operator<(const Variant& o)const {return tie(pos,ref,alt)<tie(o.pos,o.ref,o.alt);}
    bool operator==(const Variant& o)const {return pos==o.pos && ref==o.ref && alt==o.alt;}
};
struct Event { Variant var; int rawpos, qpos, len; };
struct Match {int r,q,n;};
struct Read {
    int start,end,mq,flag, leftclip=0,rightclip=0, nm=0;
    uint64_t name;
    float noise=0;
    string seq,qual;
    vector<Match> matches;
    vector<uint32_t> cigar;
    vector<Event> events;
    bool has_event(const Variant& v)const {
        auto it=lower_bound(events.begin(),events.end(),v,[](const Event& e,const Variant& v){return e.var<v;});
        return it!=events.end()&&it->var==v;
    }
    int base_at(int p)const {
        auto it=upper_bound(matches.begin(),matches.end(),p,[](int x,const Match& m){return x<m.r;});
        if(it==matches.begin())return -1;
        --it;
        return p<it->r+it->n? it->q+p-it->r : -1;
    }
};
struct Pile {
    uint16_t count[4]={0,0,0,0};
    uint16_t depth=0;
};
struct Candidate {Variant var; vector<int> reads; int rawmin=0,rawmax=0;};
struct Observation {
    int allele, q,mq,reverse,edge,start;
    uint64_t name;
};
struct Call {
    int pos,a=0,b=0,dp=0,gq=0;
    double qual=0;
    string ref;
    vector<string> alts;
    vector<int> ad;
};
struct Haplotype {string seq; vector<int> vars; double prior=0;};
struct HaplotypeRead {vector<double> cost;int mq,reverse;uint64_t name;};
struct RunObservation {int length,mq,reverse,read,phase=-1;uint64_t name;};
struct Homopolymer {int start,end,group;char base;vector<RunObservation> obs;};

class Caller {
public:
    const char* ref;
    int nref,start,end,lo,hi,rid,platform;
    vector<Read> reads;
    vector<Pile> pile;
    map<Variant,Candidate> indels;
    vector<vector<int>> bins;
    vector<Homopolymer> hp_runs;
    unordered_map<int,int> hp_index;
    vector<vector<vector<double>>> hp_prob;
    string output;
    Caller(const char* r,int nr,int s,int e,int id,int pl):ref(r),nref(nr),start(s),end(e),rid(id),platform(pl) {
        lo=max(0,start-1500);hi=min(nref,end+1500);
        pile.resize(hi-lo);bins.resize((hi-lo+511)/512);
        if(platform==2)for(int a=lo;a<hi;) {
            int b=a+1;while(b<nref&&ref[b]==ref[a])++b;
            if(b-a>=4&&b-a<=80&&basecode(ref[a])<4&&a>0&&ref[a-1]!=ref[a]&&b<hi) {
                hp_index[a-1]=hp_runs.size();hp_runs.push_back({a,b,(ref[a]=='A'||ref[a]=='T')?0:1,ref[a],{}});
            }
            a=b;
        }
    }
    Variant normalize(int p,string r,string a)const {
        while(r.size()>1 && a.size()>1 && r.back()==a.back()) {r.pop_back();a.pop_back();}
        if(r.size()!=a.size()) {
            int shifts=0;
            while(p>0 && r.back()==a.back() && shifts<1000) {
                r.pop_back();a.pop_back();--p;++shifts;
                r.insert(r.begin(),ref[p]);a.insert(a.begin(),ref[p]);
            }
        }
        while(r.size()>1 && a.size()>1 && r.front()==a.front()) {r.erase(r.begin());a.erase(a.begin());++p;}
        return {p,move(r),move(a)};
    }
    void adjust_pile(const Read& r,int delta) {
        int trim=platform?5:2;
        int aend=r.matches.back().q+r.matches.back().n,abeg=r.matches.front().q;
        for(auto m:r.matches) {
            int a=max(m.r,lo),b=min(m.r+m.n,hi);
            for(int x=a;x<b;x++) {
                int q=m.q+x-m.r;
                if(q<abeg+trim||q>=aend-trim)continue;
                if((r.leftclip>=8&&q<abeg+10+min(10,r.leftclip/10))||(r.rightclip>=8&&q>=aend-10-min(10,r.rightclip/10)))continue;
                int bc=basecode(r.seq[q]),bq=(unsigned char)r.qual[q];
                if(bc>=4||bq<(platform==2?8:13))continue;
                Pile& p=pile[x-lo];
                p.count[bc]=max(0,min(60000,int(p.count[bc])+delta));
                p.depth=max(0,min(60000,int(p.depth)+delta));
            }
        }
    }
    void parse_record(const unsigned char* p,int size) {
        if(size<32 || i32(p)!=rid)return;
        int pos=i32(p+4),nl=p[8],mq=p[9],nc=u32(p+12)&65535,flag=u32(p+12)>>16,ns=i32(p+16);
        if(pos<0 || pos>=hi || ns<1 || (flag&(4|256|512|1024)))return;
        if(!platform && (flag&2048))return;
        if(mq<3 || ((flag&2048) && mq<15))return;
        size_t need=32ULL+nl+nc*4ULL+(ns+1ULL)/2+ns;
        if(need>size_t(size) || ns>10000000)return;
        const unsigned char* cig=p+32+nl;
        const unsigned char* seq=cig+nc*4;
        const unsigned char* qual=seq+(ns+1)/2;
        const unsigned char* aux=qual+ns;
        vector<uint32_t> cg; cg.reserve(nc);
        for(int i=0;i<nc;i++)cg.push_back(u32(cig+4*i));
        // BAM stores long CIGARs in CG:B:I with a two-operation placeholder.
        int nm=0;
        while(aux+3<=p+size) {
            char a=aux[0],b=aux[1],t=aux[2];aux+=3;
            size_t k=0;
            if(t=='A'||t=='c'||t=='C')k=1;
            else if(t=='s'||t=='S')k=2;
            else if(t=='i'||t=='I'||t=='f')k=4;
            else if(t=='d')k=8;
            else if(t=='Z'||t=='H') {while(aux+k<p+size && aux[k])++k;++k;}
            else if(t=='B') {
                if(aux+5>p+size)break;
                char sub=aux[0];uint32_t count=u32(aux+1);
                int width=(sub=='c'||sub=='C')?1:(sub=='s'||sub=='S')?2:4;
                k=5ULL+count*uint64_t(width);
                if(aux+k>p+size)break;
                if(a=='C'&&b=='G'&&sub=='I') {cg.clear();cg.reserve(count);for(uint32_t j=0;j<count;j++)cg.push_back(u32(aux+5+4*j));}
            } else break;
            if(aux+k>p+size)break;
            if(a=='N'&&b=='M') {
                if(k==1)nm=*aux;else if(k==2)nm=aux[0]|(aux[1]<<8);else if(k==4)nm=i32(aux);
            }
            aux+=k;
        }
        int rend=pos;
        for(auto c:cg) {int op=c&15,len=c>>4;if(op==0||op==2||op==3||op==7||op==8)rend+=len;}
        if(rend<=lo || rend>nref || cg.empty())return;
        Read r; r.start=pos;r.end=rend;r.mq=min(60,mq==255?30:mq);r.flag=flag;r.name=hashname(p+32,nl);r.nm=nm;r.cigar=move(cg);
        if(!platform&&(flag&1)&&!(flag&2))r.mq=min(r.mq,10);
        static const char decode[]="=ACMGRSVTWYHKDBN";
        r.seq.resize(ns);r.qual.resize(ns);
        for(int i=0;i<ns;i++) {
            char b=decode[(seq[i/2]>>(i%2?0:4))&15];
            r.seq[i]=(b=='A'||b=='C'||b=='G'||b=='T')?b:'N';
            r.qual[i]=char(qual[i]==255?25:min(60,int(qual[i])));
        }
        int rp=pos,qp=0;
        for(size_t ci=0;ci<r.cigar.size();ci++) {
            auto c=r.cigar[ci];int op=c&15,len=c>>4;
            if(op==0||op==7||op==8) {
                if(qp+len>ns)return;
                r.matches.push_back({rp,qp,len});rp+=len;qp+=len;
            } else if(op==1) {
                if(qp+len>ns)return;
                if(rp>0 && len<=200 && qp>=3 && qp+len+3<=ns) {
                    string a(1,ref[rp-1]);a+=r.seq.substr(qp,len);
                    if(a.find('N')==string::npos)r.events.push_back({normalize(rp-1,string(1,ref[rp-1]),a),rp-1,qp,len});
                }
                qp+=len;
            } else if(op==2) {
                if(rp>0 && rp+len<=nref && len<=200 && qp>=3 && qp+3<=ns)
                    r.events.push_back({normalize(rp-1,string(ref+rp-1,len+1),string(1,ref[rp-1])),rp-1,qp,-len});
                rp+=len;
            } else if(op==3)rp+=len;
            else if(op==4) {if(ci==0 || (ci==1 && (r.cigar[0]&15)==5))r.leftclip=len;else r.rightclip=len;qp+=len;}
        }
        if(qp>ns || r.matches.empty())return;
        int idx=reads.size();
        adjust_pile(r,1);
        set<Variant> seen;
        for(auto& ev:r.events) {
            auto& v=ev.var;
            if(v.pos<lo || v.pos>=hi || !seen.insert(v).second)continue;
            int bq=30;
            for(int q=max(0,ev.qpos-2);q<min(ns,ev.qpos+2);q++)bq=min(bq,int((unsigned char)r.qual[q]));
            if(bq<10)continue;
            auto& ca=indels[v];ca.var=v;
            if(ca.reads.empty())ca.rawmin=ca.rawmax=ev.rawpos;
            ca.rawmin=min(ca.rawmin,ev.rawpos);ca.rawmax=max(ca.rawmax,ev.rawpos);
            ca.reads.push_back(idx);
        }
        int bi=max(0,(pos-lo)/512),bj=min((hi-lo-1)/512,(rend-1-lo)/512);
        for(int b=bi;b<=bj;b++)bins[b].push_back(idx);
        reads.push_back(move(r));
    }
    vector<int> overlapping(int p,int e)const {
        vector<int> out;
        if(p<lo || p>=hi)return out;
        for(int i:bins[(p-lo)/512])if(reads[i].start<=p && reads[i].end>=e)out.push_back(i);
        return out;
    }
    vector<Observation> snp_obs(int p,const vector<char>& alleles)const {
        vector<Observation> result;
        for(int i:overlapping(p,p+1)) {
            const Read& r=reads[i];int q=r.base_at(p);
            if(q<0)continue;
            int edge=min(q-r.matches.front().q,r.matches.back().q+r.matches.back().n-1-q);
            if(edge<(platform?5:2))continue;
            if((r.leftclip>=8 && q<r.matches.front().q+10+min(10,r.leftclip/10))||(r.rightclip>=8 && q>=r.matches.back().q+r.matches.back().n-10-min(10,r.rightclip/10)))continue;
            int bq=(unsigned char)r.qual[q];
            if(bq<(platform==2?8:13))continue;
            if(r.noise>0)bq=min(bq,max(5,int(-10*log10(r.noise))));
            int al=-1;for(int j=0;j<int(alleles.size());j++)if(r.seq[q]==alleles[j])al=j;
            if(al<0)continue;
            result.push_back({al,bq,r.mq,bool(r.flag&16),edge,r.start,r.name});
        }
        return dedup(move(result));
    }
    static vector<Observation> dedup(vector<Observation> obs) {
        sort(obs.begin(),obs.end(),[](const Observation& a,const Observation& b){return a.name<b.name;});
        vector<Observation> out;
        for(size_t i=0;i<obs.size();) {
            size_t j=i+1;Observation best=obs[i];bool conflict=false;
            while(j<obs.size()&&obs[j].name==obs[i].name) {
                if(obs[j].allele!=best.allele && abs(obs[j].q-best.q)<10)conflict=true;
                if(min(obs[j].q,obs[j].mq)>min(best.q,best.mq))best=obs[j];
                ++j;
            }
            if(!conflict)out.push_back(best);
            i=j;
        }
        return out;
    }
    int repeat_length(int pos)const {
        int best=1;
        for(int unit=1;unit<=6;unit++) {
            int a=pos,b=pos+1;
            while(a>0 && pos-a<150 && a+unit<nref && ref[a-1]==ref[a-1+unit])--a;
            while(b<nref && b-pos<150 && b-unit>=0 && ref[b]==ref[b-unit])++b;
            if(b-a>=2*unit)best=max(best,b-a);
        }
        return best;
    }
    int right_boundary(const Variant& v)const {
        if(v.ref.size()==v.alt.size())return v.pos+v.ref.size();
        string d=v.ref.size()>v.alt.size()?v.ref.substr(1):v.alt.substr(1);
        if(d.empty())return v.pos+v.ref.size();
        int p=v.pos+1,k=0;
        while(p<nref && k<1000 && ref[p]==d[k%d.size()]) {++p;++k;}
        return max(p,v.pos+int(v.ref.size()));
    }
    bool hp_variant(const Variant& v)const {
        auto it=hp_index.find(v.pos);if(it==hp_index.end())return false;
        auto& h=hp_runs[it->second];
        if(v.ref.size()!=1&&v.alt.size()!=1)return false;
        const string& s=v.ref.size()>v.alt.size()?v.ref:v.alt;
        for(size_t i=1;i<s.size();i++)if(s[i]!=h.base)return false;
        if(int(v.alt.size())-int(v.ref.size())+h.end-h.start>80)return false;
        return v.ref.size()<=size_t(h.end-h.start+1);
    }
    void calibrate_reads() {
        if(platform)return;
        for(auto& r:reads) {
            if(r.nm<3&&r.leftclip<8&&r.rightclip<8)continue;
            int bases=0,errors=0;
            for(auto m:r.matches)for(int p=max(lo,m.r);p<min(hi,m.r+m.n);p++) {
                int q=m.q+p-m.r,bc=basecode(r.seq[q]);auto& pi=pile[p-lo];
                if(bc>=4||pi.depth<5||(unsigned char)r.qual[q]<8)continue;
                ++bases;
                if(r.seq[q]!=ref[p]&&pi.count[bc]<max(2.,pi.depth*.15))++errors;
            }
            if(bases>=50&&errors>=4)r.noise=min(.2f,float(errors-1)/(bases+30)*.7f);
        }
    }
    void rescue_clips() {
        if(platform)return;
        int realigned=0;
        vector<uint16_t> clips(hi-lo,0);
        auto eligible=[&](const Read& r) {
            return r.mq>=20&&r.seq.size()<=400&&r.end-r.start>=35&&r.leftclip+r.rightclip<=110&&(r.leftclip>=8||r.rightclip>=8);
        };
        for(auto& r:reads)if(eligible(r)) {
            if(r.leftclip>=8&&r.start>=lo&&r.start<hi)clips[r.start-lo]++;
            if(r.rightclip>=8&&r.end>=lo&&r.end<hi)clips[r.end-lo]++;
        }
        for(int ri=0;ri<int(reads.size());ri++) {
            auto& r=reads[ri];if(!eligible(r))continue;
            int support=0;
            for(int p:{r.start,r.end})for(int x=max(lo,p-4);x<min(hi,p+5);x++)support+=clips[x-lo];
            if(support<2)continue;
            int qb=0,qe=r.seq.size();
            while(qb<qe&&(unsigned char)r.qual[qb]<15)++qb;
            while(qe>qb&&(unsigned char)r.qual[qe-1]<15)--qe;
            auto complex_clip=[&](int a,int b) {array<int,5> counts{};for(int q=a;q<b;q++)counts[basecode(r.seq[q])]++;return b-a>=8&&*max_element(counts.begin(),counts.end())<(b-a)*.85;};
            bool lc=r.leftclip>=8&&complex_clip(qb,min(qe,r.leftclip));
            bool rc=r.rightclip>=8&&complex_clip(max(qb,int(r.seq.size())-r.rightclip),qe);
            if(!lc&&!rc)continue;
            if(!lc)qb=max(qb,r.matches.front().q);
            if(!rc)qe=min(qe,r.matches.back().q+r.matches.back().n);
            if(qe-qb<50)continue;
            int left=max(0,r.start-r.leftclip-220),right=min(nref,r.end+r.rightclip+220);
            int n=qe-qb,m=right-left;
            if(m>1100)continue;
            const int INF=100000000;
            vector<int> prev(m+1,0),cur(m+1),ins(m+1,INF);
            vector<unsigned char> trace((n+1)*(m+1),0),itrace(trace.size()),dtrace(trace.size());
            for(int i=1;i<=n;i++) {
                cur[0]=38+(i-1);trace[i*(m+1)]=1;itrace[i*(m+1)]=i>1;int del=INF;
                int mm=min(32,int((unsigned char)r.qual[qb+i-1]))+3;
                for(int j=1;j<=m;j++) {
                    int k=i*(m+1)+j,io=prev[j]+38,ie=ins[j]+1;
                    itrace[k]=ie<io;ins[j]=min(io,ie);
                    int dopen=cur[j-1]+38,dext=del+1;dtrace[k]=dext<dopen;del=min(dopen,dext);
                    cur[j]=prev[j-1]+(r.seq[qb+i-1]==ref[left+j-1]?0:mm);trace[k]=0;
                    if(ins[j]<cur[j]){cur[j]=ins[j];trace[k]=1;}
                    if(del<cur[j]){cur[j]=del;trace[k]=2;}
                }
                prev.swap(cur);
            }
            int j=min_element(prev.begin(),prev.end())-prev.begin(),i=n,state=0;
            vector<char> ops;
            while(i>0) {
                int k=i*(m+1)+j;if(!state)state=trace[k];
                if(!state){ops.push_back('M');--i;--j;}
                else if(state==1){ops.push_back('I');state=itrace[k]?1:0;--i;}
                else {ops.push_back('D');state=dtrace[k]?2:0;--j;}
            }
            reverse(ops.begin(),ops.end());int rp=left+j,qp=qb;
            int lead=0,tail=0;for(char x:ops){if(x!='M')break;++lead;}for(auto it=ops.rbegin();it!=ops.rend();++it){if(*it!='M')break;++tail;}
            if(lead<8||tail<8)continue;
            int qr=qb,rr=rp,mismatch=0,gaps=0,gapbases=0;char last='M';
            vector<Match> matches;
            for(char op:ops) {
                if(op=='M') {
                    if(r.seq[qr]!=ref[rr])mismatch+=min(32,int((unsigned char)r.qual[qr]))+3;
                    if(last=='M'&&!matches.empty())matches.back().n++;else matches.push_back({rr,qr,1});
                    ++qr;++rr;
                }else {if(last!=op)gaps++;gapbases++;if(op=='I')qr++;else rr++;}
                last=op;
            }
            if(mismatch>min(100.,n*.65)||gaps>3||gapbases>250||gaps==0)continue;
            bool added=false;
            for(size_t k=0;k<ops.size();) {
                char op=ops[k];if(op=='M'){++rp;++qp;++k;continue;}
                size_t e=k;while(e<ops.size()&&ops[e]==op)++e;int len=e-k;
                int aft=qp+(op=='I'?len:0);
                if(len<=200&&qp-qb>=8&&qe-aft>=8&&rp>0) {
                    Variant v=op=='I'?normalize(rp-1,string(1,ref[rp-1]),string(1,ref[rp-1])+r.seq.substr(qp,len)):
                                      normalize(rp-1,string(ref+rp-1,len+1),string(1,ref[rp-1]));
                    if(v.pos>=lo&&v.pos<hi&&v.alt.find('N')==string::npos) {
                        bool present=false;for(auto& ev:r.events)if(ev.var==v)present=true;
                        if(!present) {
                            added=true;
                            r.events.push_back({v,rp-1,qp,op=='I'?len:-len});
                            auto& ca=indels[v];ca.var=v;
                            if(ca.reads.empty())ca.rawmin=ca.rawmax=rp-1;
                            ca.rawmin=min(ca.rawmin,rp-1);ca.rawmax=max(ca.rawmax,rp-1);ca.reads.push_back(ri);
                        }
                    }
                }
                if(op=='I')qp+=len;else rp+=len;k=e;
            }
            if(added&&!matches.empty()) {
                adjust_pile(r,-1);
                r.matches=move(matches);r.start=r.matches.front().r;r.end=r.matches.back().r+r.matches.back().n;
                r.leftclip=qb;r.rightclip=r.seq.size()-qe;
                adjust_pile(r,1);++realigned;
            }
        }
        if(realigned) {
            for(auto& b:bins)b.clear();
            for(int i=0;i<int(reads.size());i++) {
                const auto& r=reads[i];int a=max(0,(r.start-lo)/512),b=min(int(bins.size())-1,(r.end-1-lo)/512);
                for(int k=a;k<=b;k++)bins[k].push_back(i);
            }
        }
    }
    void call_homopolymers(vector<Call>& calls) {
        if(hp_runs.empty())return;
        constexpr int MAXL=80,DELTA=25,NDELTA=51;
        vector<vector<vector<double>>> hist(2,vector<vector<double>>(MAXL+1,vector<double>(NDELTA,0)));
        for(int ri=0;ri<int(reads.size());ri++) {
            auto& r=reads[ri];
            if(r.mq<10)continue;
            auto it=lower_bound(hp_runs.begin(),hp_runs.end(),r.start+3,[](const Homopolymer& h,int p){return h.start<p;});
            for(;it!=hp_runs.end()&&it->end<r.end-3;++it) {
                auto& h=*it;int qa=r.base_at(h.start-1),qb=r.base_at(h.end);
                if(qa<0||qb<=qa||qb-qa>120)continue;
                if((unsigned char)r.qual[qa]<8||(unsigned char)r.qual[qb]<8)continue;
                int obs=qb-qa-1,L=h.end-h.start,miss=0;
                for(int q=qa+1;q<qb;q++)if(r.seq[q]!=h.base)++miss;
                if(miss>max(1,obs/8)||(obs!=L&&miss))continue;
                h.obs.push_back({obs,r.mq,bool(r.flag&16),ri,-1,r.name});
            }
        }
        struct Marker{int pos;char ref,alt;};vector<Marker> markers;
        for(int p=lo;p<hi;p++) {
            auto& pi=pile[p-lo];int rb=basecode(ref[p]);if(rb>=4||pi.depth<12)continue;
            for(int a=0;a<4;a++)if(a!=rb&&pi.count[a]>=4&&pi.count[rb]>=4&&pi.count[a]>=pi.depth*.25&&pi.count[a]<=pi.depth*.75&&pi.count[a]+pi.count[rb]>=pi.depth*.9) {
                markers.push_back({p,ref[p],"ACGT"[a]});break;
            }
        }
        for(auto& h:hp_runs) {
            sort(h.obs.begin(),h.obs.end(),[](const auto& a,const auto& b){return a.name==b.name?a.mq>b.mq:a.name<b.name;});
            h.obs.erase(unique(h.obs.begin(),h.obs.end(),[](const auto& a,const auto& b){return a.name==b.name;}),h.obs.end());
            int L=h.end-h.start;
            for(auto& o:h.obs)if(o.mq>=20&&abs(o.length-L)<=DELTA)hist[h.group][L][o.length-L+DELTA]+=1.;
            auto mid=lower_bound(markers.begin(),markers.end(),h.start,[](const Marker& m,int p){return m.pos<p;});
            int mi=mid-markers.begin(),bestscore=0;vector<int> bestphase;
            for(int k=max(0,mi-5);k<min(int(markers.size()),mi+5);k++) {
                const auto& m=markers[k];if(abs(m.pos-h.start)>10000||(m.pos>=h.start-3&&m.pos<=h.end+3))continue;
                vector<int> phases;int a=0,b=0;
                for(auto& o:h.obs) {
                    const auto& r=reads[o.read];int q=r.base_at(m.pos),ph=-1;
                    if(q>=0&&(unsigned char)r.qual[q]>=13) {if(r.seq[q]==m.ref){ph=0;++a;}else if(r.seq[q]==m.alt){ph=1;++b;}}
                    phases.push_back(ph);
                }
                int score=2*min(a,b)+min(a+b,2*min(a,b)+8);
                if(a>=3&&b>=3&&a+b>=int(h.obs.size())*.6&&score>bestscore){bestscore=score;bestphase=move(phases);}
            }
            if(bestscore)for(int i=0;i<int(h.obs.size());i++)h.obs[i].phase=bestphase[i];
        }
        vector<vector<vector<double>>> probabilities(2,vector<vector<double>>(MAXL+1,vector<double>(MAXL+DELTA+1,0)));
        vector<vector<pair<int,double>>> variances(2);
        array<double,2> bias{};
        for(int g=0;g<2;g++) {
            double first=0,second=0;
            for(int L=5;L<=8;L++)for(int d=-2;d<=2;d++){first+=d*hist[g][L][d+DELTA];second+=d*d*hist[g][L][d+DELTA];}
            bias[g]=second>10?max(-.7,min(.7,first/second)):-.25;
        }
        for(auto& h:hp_runs)if(h.obs.size()>=12) {
            double mean=0,sq=0;int n=0,L=h.end-h.start;array<double,2> pm{},ps{};array<int,2> pn{};
            for(auto& o:h.obs)if(abs(o.length-L)<15&&o.mq>=20){mean+=o.length;sq+=o.length*o.length;n++;if(o.phase>=0){pm[o.phase]+=o.length;ps[o.phase]+=o.length*o.length;pn[o.phase]++;}}
            if(n>=12) {
                double v=max(.001,(sq-mean*mean/n)/(n-1));
                if(pn[0]>=5&&pn[1]>=5)v=max(.001,(ps[0]-pm[0]*pm[0]/pn[0]+ps[1]-pm[1]*pm[1]/pn[1])/(pn[0]+pn[1]-2));
                variances[h.group].emplace_back(L,v/L);
            }
        }
        for(int g=0;g<2;g++)for(int L=1;L<=MAXL;L++) {
            vector<double> sums(NDELTA,0);double n=0;
            // Pool nearby lengths only when the exact-length calibration sample is small.
            for(int radius=0;radius<=10;radius++) {
                for(int sign:{-1,1}) {
                    if(radius==0&&sign==1)continue;
                    int k=L+radius*sign;if(k<4||k>MAXL)continue;
                    double weight=1./(1+radius*radius*.5);
                    for(int d=0;d<NDELTA;d++){double v=hist[g][k][d]*weight;sums[d]+=v;n+=v;}
                }
                if(n>=500)break;
            }
            if(n<30) {
                for(int d=-DELTA;d<=DELTA;d++)sums[d+DELTA]+=30*exp(-abs(d)*2.);
            }
            double norm=0;
            for(int x=0;x<int(probabilities[g][L].size());x++) {
                int delta=x-L;
                double prob=.15*exp(-abs(delta)*.7)+.005;
                if(abs(delta)<=DELTA)prob+=sums[delta+DELTA];
                probabilities[g][L][x]=prob;norm+=prob;
            }
            for(auto& p:probabilities[g][L])p/=norm;
            if(L>=8) {
                vector<double> vs;
                for(int rad=1;rad<=15;rad++) {
                    vs.clear();
                    for(auto& v:variances[g])if(abs(v.first-L)<=rad&&(L<10||v.first>=10))vs.push_back(v.second);
                    if(vs.size()>=25)break;
                }
                double rate=.055;
                if(!vs.empty()) {
                    sort(vs.begin(),vs.end());
                    // A trimmed central estimate limits variance added by heterozygous loci.
                    int a=vs.size()/5,b=max(a+1,int(vs.size()*3/5));
                    rate=accumulate(vs.begin()+a,vs.begin()+b,0.)/(b-a);
                }
                double variance=max(.05,rate*L),mean=bias[g]*variance;
                double li=max(.001,(variance+mean)*.5),ld=max(.001,(variance-mean)*.5);
                vector<double> ip(50),dp(50);ip[0]=exp(-li);dp[0]=exp(-ld);
                for(int k=1;k<50;k++){ip[k]=ip[k-1]*li/k;dp[k]=dp[k-1]*ld/k;}
                auto& ps=probabilities[g][L];fill(ps.begin(),ps.end(),.00001);
                for(int i=0;i<50;i++)for(int d=0;d<50;d++){int x=L+i-d;if(x>=0&&x<int(ps.size()))ps[x]+=ip[i]*dp[d];}
                double total=accumulate(ps.begin(),ps.end(),0.);for(auto& p:ps)p/=total;
            }
        }
        for(int g=0;g<2;g++) {
            auto& p=probabilities[g][0];p[0]=.997;
            for(int k=1;k<int(p.size());k++)p[k]=.003*pow(.1,k-1)*.9;
        }
        hp_prob=probabilities;
        for(auto& h:hp_runs) {
            int p=h.start-1,L=h.end-h.start,n=h.obs.size();
            if(p<start||p>=end||n<6)continue;
            int span=L>=15?8:5;
            vector<int> lengths={L};
            for(int l=max(0,L-span);l<=min(MAXL,L+span);l++)if(l!=L)lengths.push_back(l);
            map<int,int> observations;for(auto& o:h.obs)observations[o.length]++;
            for(auto& kv:observations)if(kv.second>=3)for(int l=max(0,kv.first-2);l<=min(MAXL,kv.first+2);l++)
                if(find(lengths.begin(),lengths.end(),l)==lengths.end())lengths.push_back(l);
            vector<vector<double>> probs;
            for(auto& o:h.obs) {
                vector<double> x;double me=pow(10.,-o.mq/10.);
                for(int l:lengths)x.push_back((1-me)*probabilities[h.group][l][min(int(probabilities[h.group][l].size())-1,o.length)]+me/20.);
                probs.push_back(move(x));
            }
            vector<double> ll;vector<pair<int,int>> gt;
            double prior=.45/(1+exp(-(L-9.8)*1.2));
            vector<double> aw(lengths.size(),0);double sumaw=0,sumpair=0;
            for(int k=1;k<int(lengths.size());k++){aw[k]=exp(-.6*(abs(lengths[k]-L)-1));sumaw+=aw[k];}
            for(int a=1;a<int(lengths.size());a++)for(int b=a+1;b<int(lengths.size());b++)sumpair+=aw[a]*aw[b];
            for(int b=0;b<int(lengths.size());b++)for(int a=0;a<=b;a++) {
                double val=a==0&&b==0?log(1-prior):a==0?log(prior*.55*aw[b]/sumaw):a==b?log(prior*.35*aw[a]/sumaw):log(prior*.10*aw[a]*aw[b]/sumpair);
                double forward=0,backward=0;
                for(int i=0;i<int(probs.size());i++) {
                    auto& x=probs[i];int phase=h.obs[i].phase;
                    if(phase<0||a==b) {double v=log(.5*(x[a]+x[b]));forward+=v;backward+=v;}
                    else {
                        double v0=log(.985*x[a]+.015*x[b]),v1=log(.015*x[a]+.985*x[b]);
                        forward+=phase?v1:v0;backward+=phase?v0:v1;
                    }
                }
                double peak=max(forward,backward);
                val+=peak+log(exp(forward-peak)+exp(backward-peak))-log(2.);
                ll.push_back(val);gt.emplace_back(a,b);
            }
            int best=max_element(ll.begin(),ll.end())-ll.begin();
            double second=-1e300;for(int i=0;i<int(ll.size());i++)if(i!=best)second=max(second,ll[i]);
            double quality=(ll[best]-ll[0])*10/LN10;int gq=min(99,int((ll[best]-second)*10/LN10+.5));
            if(getenv("STRANDLINE_DEBUG_HP")) {
                map<int,int> counts;for(auto& o:h.obs)counts[o.length]++;
                ostringstream os;os<<"HP "<<p+1<<' '<<L<<' '<<n<<' '<<lengths[gt[best].first]<<' '<<lengths[gt[best].second]<<' '<<quality<<' '<<gq;
                for(auto& kv:counts)os<<' '<<kv.first<<':'<<kv.second;
                os<<'\n';cerr<<os.str();
            }
            if(best==0)continue;
            if(quality<3||gq<3)continue;
            int a=gt[best].first,b=gt[best].second,minlen=min(L,min(lengths[a],lengths[b]));
            Call c;c.pos=p;c.ref=string(ref+p,L-minlen+1);c.qual=quality;c.gq=gq;c.dp=n;
            vector<int> selected={0};
            for(int k:{a,b})if(k&&find(selected.begin(),selected.end(),k)==selected.end())selected.push_back(k);
            c.ad.resize(selected.size(),0);
            for(int i=1;i<int(selected.size());i++)c.alts.push_back(string(1,ref[p])+string(lengths[selected[i]]-minlen,h.base));
            c.a=find(selected.begin(),selected.end(),a)-selected.begin();c.b=find(selected.begin(),selected.end(),b)-selected.begin();
            if(c.a>c.b)swap(c.a,c.b);
            for(auto& x:probs) {
                int chosen=0;
                for(int i=1;i<int(selected.size());i++)if(x[selected[i]]>x[selected[chosen]])chosen=i;
                c.ad[chosen]++;
            }
            calls.push_back(move(c));
        }
    }
    // Affine-gap semiglobal alignment: the query is consumed, haplotype ends are free.
    // Costs are in decibans, making score differences directly usable as Phred evidence.
    float run_align_cost(const string& query,const string& quals,const string& hap)const {
        struct Run{char base;int n,q;};
        auto pack=[](const string& seq,const string& qual) {
            vector<Run> out;
            for(int a=0;a<int(seq.size());) {
                int b=a+1;while(b<int(seq.size())&&seq[b]==seq[a])++b;
                int q=0;for(int i=a;i<b;i++)q+=qual.empty()?25:int((unsigned char)qual[i]);
                out.push_back({seq[a],b-a,q/(b-a)});a=b;
            }
            return out;
        };
        auto qr=pack(query,quals),hr=pack(hap,"");int n=qr.size(),m=hr.size();
        vector<float> mat((n+1)*(m+1),1e8f),ins(m+1,1e8f);
        for(int j=0;j<=m;j++)mat[j]=0;
        auto emission=[&](int obs,const Run& h,bool partial) {
            if(partial&&obs<=h.n)return 0.f;
            int group=(h.base=='A'||h.base=='T')?0:1;
            if(h.n<=80&&obs<int(hp_prob[group][h.n].size()))return float(-10*log10(max(1e-9,hp_prob[group][h.n][obs])));
            double v=max(.1,h.n*.07),d=obs-h.n+.2*v;return float(min(100.,2.17147*d*d/v));
        };
        for(int i=1;i<=n;i++) {
            mat[i*(m+1)]=25+query.size()*4;float del=1e8f;
            for(int j=1;j<=m;j++) {
                int k=i*(m+1)+j;
                ins[j]=min(mat[k-(m+1)]+25,ins[j])+4*qr[i-1].n;
                del=min(mat[k-1]+25,del)+4*hr[j-1].n;
                float mc=qr[i-1].base==hr[j-1].base?emission(qr[i-1].n,hr[j-1],i==1||i==n||j==1||j==m):
                    min(90,(min(35,qr[i-1].q)+3)*min(qr[i-1].n,hr[j-1].n)+4*abs(qr[i-1].n-hr[j-1].n));
                mat[k]=min(mat[k-m-2]+mc,min(ins[j],del));
                if(i>=3&&qr[i-3].base==qr[i-1].base&&qr[i-1].base==hr[j-1].base&&qr[i-2].n<=2) {
                    int count=qr[i-3].n+qr[i-1].n;
                    float cost=min(25+4*qr[i-2].n+emission(count,hr[j-1],false),
                        (min(35,qr[i-2].q)+3.f)*qr[i-2].n+emission(count+qr[i-2].n,hr[j-1],false));
                    mat[k]=min(mat[k],mat[(i-3)*(m+1)+j-1]+cost);
                }
                if(j>=3&&hr[j-3].base==hr[j-1].base&&hr[j-1].base==qr[i-1].base&&hr[j-2].n<=2) {
                    Run merged{hr[j-1].base,hr[j-3].n+hr[j-1].n,25};
                    mat[k]=min(mat[k],mat[(i-1)*(m+1)+j-3]+25+4*hr[j-2].n+emission(qr[i-1].n,merged,false));
                }
            }
        }
        return *min_element(mat.begin()+n*(m+1),mat.end());
    }
    float align_cost(const string& query,const string& quals,const string& hap)const {
        if(platform==2&&!hp_prob.empty())return run_align_cost(query,quals,hap);
        const float INF=1e8f;
        int m=hap.size(),n=query.size();
        vector<float> prev(m+1,0),cur(m+1),ins(m+1,INF);
        float go=platform==2?25.f:platform==1?38.f:42.f;
        float ge=platform==2?5.f:platform==1?7.f:8.f;
        for(int i=1;i<=n;i++) {
            cur[0]=go+(i-1)*ge;float del=INF;
            float mismatch=min(35,int((unsigned char)quals[i-1]))+3.f;
            for(int j=1;j<=m;j++) {
                ins[j]=min(prev[j]+go,ins[j]+ge);
                del=min(cur[j-1]+go,del+ge);
                float mc=(query[i-1]==hap[j-1]||query[i-1]=='N'||hap[j-1]=='N')?0:mismatch;
                cur[j]=min(prev[j-1]+mc,min(ins[j],del));
            }
            prev.swap(cur);
        }
        return *min_element(prev.begin(),prev.end());
    }
    bool local_query(const Read& r,int left,int right,string& seq,string& qual)const {
        int qb=r.matches.front().q,qe=r.matches.back().q+r.matches.back().n;
        if(!platform) {
            auto useful_clip=[&](int a,int b){array<int,5> counts{};for(int q=a;q<b;q++)counts[basecode(r.seq[q])]++;return b>a&&*max_element(counts.begin(),counts.end())<(b-a)*.85;};
            int a=max(0,qb-min(20,r.leftclip)),b=min(int(r.seq.size()),qe+min(20,r.rightclip));
            if(useful_clip(a,qb))qb=a;
            if(useful_clip(qe,b))qe=b;
        }
        int a=left+5,b=right-5;
        if(r.start<a) {
            auto it=lower_bound(r.matches.begin(),r.matches.end(),a,[](const Match& m,int p){return m.r+m.n<=p;});
            qb=it==r.matches.end()?-1:it->q+max(0,a-it->r);
            if(qb<0)return false;
        }
        if(r.end>b) {
            auto it=lower_bound(r.matches.begin(),r.matches.end(),b,[](const Match& m,int p){return m.r<p;});
            qe=-1;if(it!=r.matches.begin()) {--it;qe=it->q+min(it->n,b-it->r);}
            if(qe<0)return false;
        }
        while(qb<qe && (unsigned char)r.qual[qb]<8)++qb;
        while(qe>qb && (unsigned char)r.qual[qe-1]<8)--qe;
        if(qe-qb<15 || qe-qb>2000)return false;
        seq=r.seq.substr(qb,qe-qb);qual=r.qual.substr(qb,qe-qb);
        return true;
    }
    vector<Observation> realign_indel_obs(const vector<Candidate*>& candidates)const {
        int p=candidates[0]->var.pos,left=max(0,p-45),right=p+1,reflen=1;
        for(auto c:candidates) {right=max(right,right_boundary(c->var));reflen=max(reflen,int(c->var.ref.size()));}
        right=min(nref,right+45);
        if(right-left>1400)return indel_obs(candidates);
        vector<string> haps={string(ref+left,right-left)};
        for(auto c:candidates) {
            const auto& v=c->var;
            haps.push_back(string(ref+left,p-left)+v.alt+string(ref+p+v.ref.size(),right-p-v.ref.size()));
        }
        vector<Observation> result;
        for(int i:overlapping(p,p+1)) {
            const Read& r=reads[i];string seq,qual;
            if(!local_query(r,left,right,seq,qual))continue;
            vector<float> scores;for(auto& h:haps)scores.push_back(align_cost(seq,qual,h));
            int best=min_element(scores.begin(),scores.end())-scores.begin();
            float second=1e9;for(int j=0;j<int(scores.size());j++)if(j!=best)second=min(second,scores[j]);
            float diff=second-scores[best];
            if(diff<3 || scores[best]>max(100.f,seq.size()*(platform==2?5.f:2.5f)))continue;
            result.push_back({best,min(40,int(diff)),r.mq,bool(r.flag&16),20,r.start,r.name});
        }
        return dedup(move(result));
    }
    vector<Variant> decompose_haplotype(const string& hap,int left,int right)const {
        string reference(ref+left,right-left);
        int n=reference.size(),m=hap.size();
        const int INF=100000000;
        vector<int> prev(m+1),cur(m+1),ins(m+1,INF);
        vector<unsigned char> trace((n+1)*(m+1),0),itrace(trace.size()),dtrace(trace.size());
        for(int j=1;j<=m;j++){prev[j]=6+j-1;trace[j]=2;dtrace[j]=1;}
        for(int i=1;i<=n;i++) {
            cur[0]=6+i-1;trace[i*(m+1)]=1;itrace[i*(m+1)]=1;
            int del=INF;
            for(int j=1;j<=m;j++) {
                int k=i*(m+1)+j;
                int io=prev[j]+6,ie=ins[j]+1;
                itrace[k]=ie<io;ins[j]=min(io,ie);
                int dopen=cur[j-1]+6,dext=del+1;
                dtrace[k]=dext<dopen;del=min(dopen,dext);
                int mm=prev[j-1]+(reference[i-1]==hap[j-1]?0:5);
                cur[j]=mm;trace[k]=0;
                if(ins[j]<cur[j]){cur[j]=ins[j];trace[k]=1;}
                if(del<cur[j]){cur[j]=del;trace[k]=2;}
            }
            prev.swap(cur);
        }
        int i=n,j=m,state=0;vector<char> ops;
        while(i||j) {
            int k=i*(m+1)+j;
            if(state==0)state=trace[k];
            if(state==0){ops.push_back(reference[i-1]==hap[j-1]?'M':'X');--i;--j;}
            else if(state==1){ops.push_back('D');state=itrace[k]?1:0;--i;}
            else {ops.push_back('I');state=dtrace[k]?2:0;--j;}
        }
        reverse(ops.begin(),ops.end());
        vector<Variant> out;int rp=left,qp=0;
        for(size_t k=0;k<ops.size();) {
            char op=ops[k];
            if(op=='M'){++rp;++qp;++k;continue;}
            if(op=='X'){out.push_back({rp,string(1,ref[rp]),string(1,hap[qp])});++rp;++qp;++k;continue;}
            size_t e=k;while(e<ops.size()&&ops[e]==op)++e;
            int len=e-k;
            if(rp>0) {
                if(op=='I')out.push_back(normalize(rp-1,string(1,ref[rp-1]),string(1,ref[rp-1])+hap.substr(qp,len)));
                else out.push_back(normalize(rp-1,string(ref+rp-1,len+1),string(1,ref[rp-1])));
            }
            if(op=='I')qp+=len;else rp+=len;
            k=e;
        }
        sort(out.begin(),out.end());return out;
    }
    vector<int> region_reads(int left,int right)const {
        vector<int> ids;
        int a=max(0,(left-lo)/512),b=min(int(bins.size())-1,(right-1-lo)/512);
        for(int k=a;k<=b;k++)for(int i:bins[k])if(reads[i].start<right && reads[i].end>left)ids.push_back(i);
        sort(ids.begin(),ids.end());ids.erase(unique(ids.begin(),ids.end()),ids.end());
        return ids;
    }
    bool call_cluster(vector<Variant> vars,int coreleft,int coreright,vector<Call>& calls,set<int>& replaced)const {
        if(vars.empty()||vars.size()>64)return false;
        sort(vars.begin(),vars.end());vars.erase(unique(vars.begin(),vars.end()),vars.end());
        int left=max(lo,coreleft-45),right=min(hi,coreright+45);
        if(right-left>1000)return false;
        auto ids=region_reads(coreleft,coreright);
        if(ids.size()>500) {
            nth_element(ids.begin(),ids.begin()+500,ids.end(),[&](int a,int b){return reads[a].name<reads[b].name;});
            ids.resize(500);sort(ids.begin(),ids.end());
        }
        map<vector<int>,int> sets;
        struct Signature {uint64_t known,alt;int count;};
        map<pair<uint64_t,uint64_t>,int> signatures;
        vector<int> bounds;int context_repeat=1;
        for(auto& v:vars){bounds.push_back(right_boundary(v));if(v.ref.size()!=v.alt.size())context_repeat=max(context_repeat,repeat_length(v.pos+1));}
        sets[{}]=1000000;
        for(int j=0;j<int(vars.size());j++)sets[{j}]=0;
        for(int i:ids) {
            const auto& r=reads[i];vector<int> set;uint64_t seen=0,alt=0;
            for(int j=0;j<int(vars.size());j++) {
                const auto& v=vars[j];bool yes=false,known=false;
                if(v.ref.size()==1&&v.alt.size()==1) {
                    int q=r.base_at(v.pos);yes=q>=0&&r.seq[q]==v.alt[0]&&(unsigned char)r.qual[q]>=13;
                    known=q>=0&&r.seq[q]!='N'&&(unsigned char)r.qual[q]>=20;
                } else {
                    yes=r.has_event(v);known=yes;
                    if(!yes&&r.start<v.pos-3&&r.end>bounds[j]+3) {
                        auto ei=lower_bound(r.events.begin(),r.events.end(),v.pos-2,[](const Event& e,int p){return e.var.pos<p;});
                        known=ei==r.events.end()||ei->var.pos>bounds[j]+2;
                    }
                }
                if(known)seen|=1ULL<<j;
                if(yes)alt|=1ULL<<j;
                if(yes) {sets[{j}]++;set.push_back(j);}
            }
            if(set.size()>1)sets[set]+=3;
            if(seen)signatures[{seen,alt&seen}]++;
        }
        // Enumerate combinations for small clusters; larger clusters are guided by reads.
        int nv=vars.size();
        if(nv<=6)for(int mask=1;mask<(1<<nv);mask++) {
            vector<int> s;for(int j=0;j<nv;j++)if(mask&(1<<j))s.push_back(j);
            sets.emplace(move(s),-1);
        }
        else {
            for(int a=0;a<nv;a++)for(int b=a+1;b<nv;b++)if(sets[{a}]>=2&&sets[{b}]>=2)sets.emplace(vector<int>{a,b},-1);
            vector<Signature> beam;
            for(auto& kv:signatures)beam.push_back({kv.first.first,kv.first.second,kv.second});
            auto rank=[](const Signature& a,const Signature& b) {
                int x=2*__builtin_popcountll(a.known)+min(12,a.count),y=2*__builtin_popcountll(b.known)+min(12,b.count);
                if(x!=y)return x>y;
                return tie(a.known,a.alt)<tie(b.known,b.alt);
            };
            for(int round=0;round<5;round++) {
                sort(beam.begin(),beam.end(),rank);if(beam.size()>64)beam.resize(64);
                map<pair<uint64_t,uint64_t>,int> expanded;
                for(auto& s:beam)expanded[{s.known,s.alt}]=s.count;
                for(int a=0;a<int(beam.size());a++)for(int b=a+1;b<int(beam.size());b++) {
                    const auto& x=beam[a];const auto& y=beam[b];uint64_t shared=x.known&y.known;
                    if(((x.alt^y.alt)&shared)||(__builtin_popcountll(shared)<2&&!(x.alt&y.alt)))continue;
                    uint64_t known=x.known|y.known,alt=x.alt|y.alt;
                    auto key=make_pair(known,alt);expanded[key]=max(expanded[key],min(20,x.count+y.count));
                }
                beam.clear();for(auto& kv:expanded)beam.push_back({kv.first.first,kv.first.second,kv.second});
            }
            sort(beam.begin(),beam.end(),rank);set<uint64_t> picked;
            for(auto& s:beam) {
                if(!s.alt||!picked.insert(s.alt).second)continue;
                vector<int> subset;for(int j=0;j<nv;j++)if(s.alt&(1ULL<<j))subset.push_back(j);
                sets[subset]=max(sets[subset],150+__builtin_popcountll(s.known));
                if(picked.size()>=24)break;
            }
        }
        vector<pair<vector<int>,int>> options(sets.begin(),sets.end());
        sort(options.begin(),options.end(),[](const auto& a,const auto& b){if(a.second!=b.second)return a.second>b.second;return a.first.size()<b.first.size();});
        vector<Haplotype> haps;unordered_map<string,int> known;
        for(auto& opt:options) {
            int rp=left;string seq;bool ok=true;double prior=0;
            for(int j:opt.first) {
                const auto& v=vars[j];
                if(v.pos<rp||v.pos+int(v.ref.size())>right){ok=false;break;}
                seq+=string(ref+rp,v.pos-rp);seq+=v.alt;rp=v.pos+v.ref.size();
                prior+=log(v.ref.size()==v.alt.size()?.001:.001);
            }
            if(!ok)continue;
            seq+=string(ref+rp,right-rp);
            auto it=known.find(seq);
            if(it!=known.end()) {
                if(prior>haps[it->second].prior){haps[it->second].vars=opt.first;haps[it->second].prior=prior;}
                continue;
            }
            if(haps.size()>=64)continue;
            known[seq]=haps.size();haps.push_back({move(seq),opt.first,prior});
        }
        if(haps.size()<2)return false;
        int nh=haps.size();
        vector<HaplotypeRead> evidence;
        for(int i:ids) {
            const auto& r=reads[i];string seq,qual;
            if(!local_query(r,left,right,seq,qual))continue;
            vector<double> costs;for(auto& h:haps)costs.push_back(align_cost(seq,qual,h.seq));
            double best=*min_element(costs.begin(),costs.end());
            if(best>max(100.,seq.size()*(platform==2?5.:2.5)))continue;
            double cap=platform==2?35.:50.;
            for(auto& x:costs)x=min(cap,x-best);
            if(*max_element(costs.begin(),costs.end())<3)continue;
            evidence.push_back({move(costs),r.mq,bool(r.flag&16),r.name});
        }
        sort(evidence.begin(),evidence.end(),[](const auto& a,const auto& b){return a.name<b.name;});
        vector<HaplotypeRead> ev;
        for(auto& x:evidence) {
            if(!ev.empty() && ev.back().name==x.name) {
                auto& z=ev.back();
                for(int j=0;j<nh;j++)z.cost[j]+=x.cost[j];
                z.mq=min(z.mq,x.mq);
            }else ev.push_back(x);
        }
        if(ev.size()<2)return false;
        for(auto& x:ev) {
            double mn=*min_element(x.cost.begin(),x.cost.end());
            double err=platform==2?.025:platform==1?(context_repeat>=8?.018:.006):.001;
            double me=min(.4,pow(10.,-x.mq/10.));err=max(err,me);
            for(int h=0;h<nh;h++) {double eh=max(err,h!=0&&!platform?.003:0.);auto& v=x.cost[h];v=(1-eh)*pow(10.,-min(50.,v-mn)/10.)+eh;}
        }
        vector<double> ll;vector<pair<int,int>> pairs;
        for(int b=0;b<nh;b++)for(int a=0;a<=b;a++) {
            set<int> unionvars(haps[a].vars.begin(),haps[a].vars.end());unionvars.insert(haps[b].vars.begin(),haps[b].vars.end());
            double value=0;
            set<int> positions;
            for(int j:unionvars) {
                if(positions.insert(vars[j].pos).second)value+=log(.001);
                else value+=log(.20);
            }
            if(a==b && a!=0)value+=log(.5);
            for(auto& x:ev)value+=log(.5*(x.cost[a]+x.cost[b]));
            ll.push_back(value);pairs.emplace_back(a,b);
        }
        int best=max_element(ll.begin(),ll.end())-ll.begin(),ha=pairs[best].first,hb=pairs[best].second;
        // Haplotype likelihoods distinguish shifted gaps and nearby competing events.
        // Canonical decomposition is performed only after selecting the two sequences.
        vector<vector<Variant>> decomposed(nh);
        for(int h=0;h<nh;h++) {
            for(int j:haps[h].vars)decomposed[h].push_back(vars[j]);
        }
        vector<Variant> va=decompose_haplotype(haps[ha].seq,left,right),vb=decompose_haplotype(haps[hb].seq,left,right);
        map<Variant,array<int,2>> selected;
        for(auto& v:va)selected[v][0]=1;
        for(auto& v:vb)selected[v][1]=1;
        bool selected_indel=false;
        for(auto& kv:selected)if(kv.first.ref.size()!=kv.first.alt.size())selected_indel=true;
        // Use sequence membership for marginal allele quality, also for equivalent decompositions.
        for(int h=0;h<nh;h++)if(h==ha||h==hb||haps[h].vars.size()>1)decomposed[h]=decompose_haplotype(haps[h].seq,left,right);
        if(platform!=2&&selected_indel)for(auto& v:vars)if(v.ref.size()==v.alt.size())replaced.insert(v.pos);
        for(auto it=selected.begin();it!=selected.end();) {
            int p=it->first.pos;vector<pair<Variant,array<int,2>>> site;
            while(it!=selected.end()&&it->first.pos==p){site.push_back(*it);++it;}
            if(p<start||p>=end)continue;
            int rl=1;for(auto& x:site)rl=max(rl,int(x.first.ref.size()));
            Call c;c.pos=p;c.ref=string(ref+p,rl);c.dp=ev.size();c.ad.resize(site.size()+1,0);c.qual=999;c.gq=99;
            bool badstrand=false,onlysnp=true;
            for(int j=0;j<int(site.size());j++) {
                const auto& v=site[j].first;auto dose=site[j].second;
                if(v.ref.size()!=v.alt.size())onlysnp=false;
                c.alts.push_back(v.alt+c.ref.substr(v.ref.size()));
                if(dose[0])c.a=j+1;
                if(dose[1])c.b=j+1;
                double no=-1e300,other=-1e300;
                vector<int> has(nh,0);
                for(int h=0;h<nh;h++)has[h]=find(decomposed[h].begin(),decomposed[h].end(),v)!=decomposed[h].end();
                for(int k=0;k<int(pairs.size());k++) {
                    int d=has[pairs[k].first]+has[pairs[k].second];
                    if(d==0)no=max(no,ll[k]);
                    if(d!=dose[0]+dose[1])other=max(other,ll[k]);
                }
                c.qual=min(c.qual,max(0.,(ll[best]-no)*10/LN10));
                c.gq=min(c.gq,int(min(99.,max(0.,(ll[best]-other)*10/LN10))+.5));
                int af=0,ar=0,rf=0,rr=0;
                for(auto& x:ev) {
                    double yes=0,notv=0;
                    for(int h=0;h<nh;h++)(has[h]?yes:notv)=max(has[h]?yes:notv,x.cost[h]);
                    if(yes>notv*1.8){c.ad[j+1]++;(x.reverse?ar:af)++;}
                    else if(notv>yes*1.8){(x.reverse?rr:rf)++;if(j==0)c.ad[0]++;}
                }
                if(af+ar>=5&&(!af||!ar)&&rf+rr>=8) {
                    double opposite=double(af?rr:rf)/(rf+rr);
                    if(pow(max(.01,1-opposite),af+ar)<.0003)badstrand=true;
                }
            }
            if(c.a>c.b)swap(c.a,c.b);
            bool ok=c.qual>=(ev.size()<=12?5:10)&&c.gq>=(ev.size()<=12?2:3);
            if(badstrand||((platform==2||!selected_indel)&&onlysnp))ok=false;
            for(int al:{c.a,c.b})if(al>0&&(c.ad[al]<2||c.ad[al]<.10*(c.ad[al]+c.ad[0])))ok=false;
            if(ok)calls.push_back(move(c));
        }
        return true;
    }
    bool genotype(Call& call, vector<Observation> obs, bool indel)const {
        int na=call.alts.size()+1;
        if(obs.empty() || na<2)return false;
        vector<double> ll;vector<pair<int,int>> gt;
        double prior=0.001;
        int rep=indel?repeat_length(call.pos+1):1;
        vector<int> ad(na,0),fwd(na,0),rev(na,0);
        for(auto& o:obs) {if(o.allele>=0 && o.allele<na){ad[o.allele]++;(o.reverse?rev:fwd)[o.allele]++;}}
        for(int b=0;b<na;b++)for(int a=0;a<=b;a++) {
            double v=(a==0&&b==0)?log(1-prior):log(prior*((a==0)?.65:(a==b)?.30:.05));
            for(auto& o:obs) {
                double e=pow(10.,-min(o.q,40)/10.);
                if(indel)e=max(e,platform==2?(rep>=8?.10:.045):(platform==1?(rep>=8?.03:.006):(rep>=8?.004:.0015)));
                else e=max(e,platform==2?.008:.00075);
                double me=min(.5,pow(10.,-o.mq/10.));
                e=min(.6,e+me*.75);
                double pa=(o.allele==a)?1-e:e/(indel?2.:3.);
                double pb=(o.allele==b)?1-e:e/(indel?2.:3.);
                if(!indel&&o.allele==0) {if(a!=0)pa=max(pa,.002);if(b!=0)pb=max(pb,.002);}
                v+=log((pa+pb)*.5);
            }
            ll.push_back(v);gt.emplace_back(a,b);
        }
        int best=max_element(ll.begin(),ll.end())-ll.begin();
        if(best==0)return false;
        double second=-1e300;for(int i=0;i<int(ll.size());i++)if(i!=best)second=max(second,ll[i]);
        call.a=gt[best].first;call.b=gt[best].second;
        call.qual=max(0.,(ll[best]-ll[0])*10/LN10);
        call.gq=min(99,int(max(0.,(ll[best]-second)*10/LN10)+.5));
        call.dp=obs.size();call.ad=ad;
        if(call.qual<(obs.size()<=12?5:10) || call.gq<(obs.size()<=12?2:3))return false;
        set<int> used={call.a,call.b};used.erase(0);
        for(int al:used) {
            int n=ad[al];
            if(n<2 || n<obs.size()*(platform==2 && indel?.16:.10))return false;
            if(n>=5 && (!fwd[al] || !rev[al]) && ad[0]>=8) {
                double opposite=double(fwd[al]?rev[0]:fwd[0])/max(1,ad[0]);
                if(pow(max(.01,1-opposite),n)<.0003)return false;
            }
        }
        return true;
    }
    vector<Observation> indel_obs(const vector<Candidate*>& candidates)const {
        int p=candidates[0]->var.pos;
        vector<Observation> out;
        int maxend=p+1;
        for(auto c:candidates)maxend=max(maxend,c->rawmax+int(c->var.ref.size()));
        for(int i:overlapping(p,p+1)) {
            const Read& r=reads[i];int al=0,evq=-1;
            bool other=false;
            for(auto& ev:r.events) {
                for(int j=0;j<int(candidates.size());j++)if(ev.var==candidates[j]->var) {al=j+1;evq=ev.qpos;}
                if(ev.var.pos>=p-3 && ev.var.pos<=maxend+2 && !al)other=true;
            }
            int q=r.base_at(p);
            if(al==0 && (q<0 || r.end<maxend+3 || r.start>p-3 || other))continue;
            if(evq>=0)q=evq;
            if(q<0)continue;
            int edge=min(q-r.matches.front().q,r.matches.back().q+r.matches.back().n-q-1);
            if(edge<3)continue;
            int bq=35;
            for(int x=max(0,q-2);x<min(int(r.qual.size()),q+3);x++)bq=min(bq,int((unsigned char)r.qual[x]));
            if(bq<10)continue;
            out.push_back({al,bq,r.mq,bool(r.flag&16),edge,r.start,r.name});
        }
        return dedup(move(out));
    }
    string format_call(Call c)const {
        vector<int> used={c.a,c.b};sort(used.begin(),used.end());used.erase(unique(used.begin(),used.end()),used.end());
        used.erase(remove(used.begin(),used.end(),0),used.end());
        if(used.empty())return "";
        vector<string> alleles={c.ref};vector<int> ad={c.ad[0]};
        int a=0,b=0;
        for(int u:used) {alleles.push_back(c.alts[u-1]);ad.push_back(c.ad[u]);if(c.a==u)a=alleles.size()-1;if(c.b==u)b=alleles.size()-1;}
        // Trim shared suffixes/prefixes while preserving VCF anchoring.
        bool trim=true;
        while(trim) {
            char t=alleles[0].back();for(auto& s:alleles)if(s.size()<=1||s.back()!=t)trim=false;
            if(trim)for(auto& s:alleles)s.pop_back();
        }
        trim=true;
        while(trim) {
            char t=alleles[0].front();for(auto& s:alleles)if(s.size()<=1||s.front()!=t)trim=false;
            if(trim){for(auto& s:alleles)s.erase(s.begin());++c.pos;}
        }
        if(c.pos<start||c.pos>=end || string(ref+c.pos,alleles[0].size())!=alleles[0])return "";
        ostringstream o;o<<"chr20\t"<<c.pos+1<<"\t.\t"<<alleles[0]<<'\t';
        for(size_t i=1;i<alleles.size();i++){if(i>1)o<<',';o<<alleles[i];}
        o<<'\t'<<fixed<<setprecision(1)<<min(999.,c.qual)<<"\tPASS\tDP="<<c.dp<<"\tGT:GQ:DP:AD\t"<<a<<'/'<<b<<':'<<c.gq<<':'<<c.dp<<':';
        for(size_t i=0;i<ad.size();i++){if(i)o<<',';o<<ad[i];}o<<'\n';return o.str();
    }
    void finish() {
        vector<Call> calls;
        rescue_clips();
        for(auto& r:reads)sort(r.events.begin(),r.events.end(),[](const Event& a,const Event& b){return a.var<b.var;});
        calibrate_reads();
        if(platform==2)call_homopolymers(calls);
        vector<Variant> snpvars;
        for(int p=lo;p<hi;p++) {
            auto& pi=pile[p-lo];int rb=basecode(ref[p]);if(rb>3||pi.depth<2)continue;
            for(int b=0;b<4;b++)if(b!=rb&&pi.count[b]>=2&&pi.count[b]>=pi.depth*.07)
                snpvars.push_back({p,string(1,ref[p]),string(1,"ACGT"[b])});
        }
        for(int p=start;p<end;p++) {
            const Pile& pi=pile[p-lo];int rb=basecode(ref[p]);if(rb>3||pi.depth<2)continue;
            vector<char> alleles={ref[p]};
            for(int b=0;b<4;b++)if(b!=rb && pi.count[b]>=2 && pi.count[b]>=pi.depth*.07)alleles.push_back("ACGT"[b]);
            if(alleles.size()<2)continue;
            Call c;c.pos=p;c.ref=string(1,ref[p]);for(size_t i=1;i<alleles.size();i++)c.alts.push_back(string(1,alleles[i]));
            if(genotype(c,snp_obs(p,alleles),false))calls.push_back(move(c));
        }
        struct Region {int a,b;};
        vector<Region> regions;
        auto seed=[&](const Candidate& c) {
            if(platform==2) {
                if(hp_variant(c.var))return false;
                return c.reads.size()>=3&&c.reads.size()>=pile[c.var.pos-lo].depth*.08;
            }
            if(c.reads.size()>=2)return true;
            return platform!=2&&!c.reads.empty()&&reads[c.reads[0]].mq>=25&&pile[c.var.pos-lo].depth<=18;
        };
        for(auto& kv:indels) {
            auto& c=kv.second;if(!seed(c))continue;
            int a=max(lo,c.var.pos-20),b=min(hi,right_boundary(c.var)+20);
            if(!regions.empty()&&a<=regions.back().b)regions.back().b=max(regions.back().b,b);
            else regions.push_back({a,b});
        }
        set<int> processed,replaced;
        vector<Call> cluster_calls;
        for(auto region:regions) {
            vector<Variant> vars;int a=region.b,b=region.a;
            auto it=indels.lower_bound(Variant{region.a,"",""});
            for(;it!=indels.end()&&it->first.pos<region.b;++it) {
                auto& v=it->first;
                if(platform==2&&(hp_variant(v)||!seed(it->second)))continue;
                vars.push_back(v);a=min(a,v.pos);b=max(b,right_boundary(v));
            }
            auto si=lower_bound(snpvars.begin(),snpvars.end(),Variant{region.a,"",""});
            for(;si!=snpvars.end()&&si->pos<region.b;++si) {vars.push_back(*si);a=min(a,si->pos);b=max(b,si->pos+1);}
            if(vars.size()<2)continue;
            if(call_cluster(vars,a,b,cluster_calls,replaced))for(auto& v:vars)if(v.ref.size()!=v.alt.size())processed.insert(v.pos);
        }
        calls.erase(remove_if(calls.begin(),calls.end(),[&](const Call& c){return replaced.count(c.pos);}),calls.end());
        calls.insert(calls.end(),cluster_calls.begin(),cluster_calls.end());
        for(auto it=indels.begin();it!=indels.end();) {
            int p=it->first.pos;vector<Candidate*> ca;
            while(it!=indels.end()&&it->first.pos==p) {if(seed(it->second))ca.push_back(&it->second);++it;}
            if(ca.empty()||p<start||p>=end||processed.count(p))continue;
            sort(ca.begin(),ca.end(),[](Candidate* a,Candidate* b){return a->reads.size()>b->reads.size();});
            if(ca.size()>4)ca.resize(4);
            int reflen=1;for(auto c:ca)reflen=max(reflen,int(c->var.ref.size()));
            Call c;c.pos=p;c.ref=string(ref+p,reflen);
            for(auto v:ca)c.alts.push_back(v->var.alt+c.ref.substr(v->var.ref.size()));
            if(genotype(c,realign_indel_obs(ca),true))calls.push_back(move(c));
        }
        vector<pair<int,string>> lines;
        for(auto& c:calls) {string line=format_call(c);if(!line.empty())lines.emplace_back(stoi(line.substr(6)),move(line));}
        sort(lines.begin(),lines.end());
        for(auto& kv:lines)output+=kv.second;
    }
};

extern "C" {
void* caller_new(const char* ref,int nref,int start,int end,int rid,int platform) {
    try {return new Caller(ref,nref,start,end,rid,platform);}catch(const exception& e){cerr<<e.what()<<'\n';return nullptr;}
}
int caller_add(void* ptr,const char* data,size_t size) {
    try {
        Caller& c=*static_cast<Caller*>(ptr);size_t off=0;
        while(off+4<=size) {int n=i32((const unsigned char*)data+off);off+=4;if(n<32||off+n>size)return 1;c.parse_record((const unsigned char*)data+off,n);off+=n;}
        return off!=size;
    }catch(const exception& e){cerr<<e.what()<<'\n';return 1;}
}
const char* caller_finish(void* ptr) {
    try{Caller& c=*static_cast<Caller*>(ptr);c.finish();return c.output.c_str();}catch(const exception& e){cerr<<e.what()<<'\n';return nullptr;}
}
void caller_free(void* ptr){delete static_cast<Caller*>(ptr);}
}
