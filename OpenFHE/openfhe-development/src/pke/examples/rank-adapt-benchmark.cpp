// Standalone benchmark for the MODHE fork: client Encrypt and server RankUp.
#include "rank-adapt.h"
#include <chrono>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>
using namespace lbcrypto;
using namespace rankadapt;
using Clock = std::chrono::steady_clock;
using Slots = std::vector<std::complex<double>>;
static double Ms(Clock::time_point a, Clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b-a).count();
}
static CryptoContext<DCRTModule> Context(unsigned n, unsigned rank, unsigned depth,
                                        unsigned digits, bool toy) {
    CCParams<CryptoContextCKKSMod> p;
    p.SetSecurityLevel(toy ? HEStd_NotSet : HEStd_128_classic);
    p.SetRingDim(n);
    p.SetModuleRank(rank);
    p.SetMultiplicativeDepth(depth);
    p.SetFirstModSize(60);
    p.SetScalingModSize(50);
    p.SetNumLargeDigits(digits);
    p.SetBatchSize(n/2);
    p.SetSecretKeyDist(UNIFORM_TERNARY);
    p.SetScalingTechnique(FIXEDMANUAL);
    auto cc = GenCryptoContext(p);
    cc->Enable(PKE); cc->Enable(KEYSWITCH); cc->Enable(LEVELEDSHE);
    return cc;
}
static Slots Decode(const CryptoContext<DCRTModule>& cc, const PrivateKey<DCRTModule>& sk,
                    ConstCiphertext<DCRTModule> ct, unsigned slots) {
    Plaintext p;
    cc->Decrypt(sk, ct, &p); p->SetLength(slots);
    return p->GetCKKSPackedValue();
}
static double Error(const Slots& a, const Slots& b) {
    Require(a.size() == b.size(), "Decoded slot count differs");
    double e = 0;
    for (size_t i=0; i<a.size(); ++i) {
        double d = std::abs(a[i]-b[i]);
        Require(std::isfinite(d), "Non-finite decryption result");
        e = std::max(e, d);
    }
    return e;
}
static uint64_t Bytes(const DCRTModule& x) {
    uint64_t bytes=0;
    for (size_t i=0; i<x.GetModuleRows()*x.GetModuleCols(); ++i) {
        const auto& p=x.GetDCRTPolyAt(i);
        for (size_t j=0; j<p.GetNumOfElements(); ++j)
            bytes += uint64_t(p.GetElementAtIndex(j).GetLength()) *
                     ((p.GetElementAtIndex(j).GetModulus().GetMSB()+7)/8);
    }
    return bytes;
}
static uint64_t Bytes(ConstCiphertext<DCRTModule> x) {
    uint64_t bytes=0; for (const auto& e:x->GetElements()) bytes+=Bytes(e); return bytes;
}
int main(int argc, char** argv) {
    try {
        std::map<std::string,unsigned> options{{"--n",16384},{"--rank",4},{"--depth",2},
            {"--digits",1},{"--setups",3},{"--trials",20},{"--warmup",3}};
        bool toy=false; std::string file="rank-adapt-raw.csv";
        for (int i=1;i<argc;++i) {
            std::string k=argv[i];
            if (k=="--help") {
                std::cout << "--n N --rank R --depth D --digits D --setups N --trials N --warmup N --csv PATH [--toy]\n"
                          << "depth 0 = one-prime Q; depth >=1 = multiple RNS primes. No bootstrap.\n";
                return 0;
            }
            if (k=="--toy") {toy=true; continue;}
            Require(i+1<argc,"Missing option value");
            std::string val=argv[++i];
            if (k=="--csv") {file=val;continue;}
            Require(options.count(k),"Unknown option");
            size_t end=0; auto v=std::stoul(val,&end);
            Require(!val.empty() && val[0]!='-' && end==val.size() && v<1000000,"Invalid integer");
            options[k]=v;
        }
        unsigned n=options["--n"], r=options["--rank"], depth=options["--depth"], digits=options["--digits"];
        Require(n>=1024 && !(n&(n-1)),"N must be a power of two >=1024");
        Require(r>=2 && r<=16 && depth<=16 && digits>=1 && digits<=depth+1,"Invalid rank/depth/digits");
        Require(options["--setups"]>0 && options["--trials"]>0,"Setups and trials must be positive");
        auto client=Context(n,1,depth,digits,toy), server=Context(n,r,depth,digits,toy);
        auto sp=std::dynamic_pointer_cast<CryptoParametersCKKSMod>(server->GetCryptoParameters());
        std::cerr << "n="<<n<<" rank="<<r<<" Q primes="<<sp->GetElementParams()->GetParams().size()
                  <<" log2(Q) ceiling="<<sp->GetElementParams()->GetModulus().GetMSB()
                  <<" P primes="<<sp->GetParamsP()->GetParams().size()
                  <<" security="<<(toy?"UNCHECKED toy":"fork HEStd_128_classic checks on BOTH ranks")<<"\n";
        if (depth==0) Require(sp->GetElementParams()->GetParams().size()==1,"Expected single-prime ciphertext modulus");
        std::ofstream out(file); Require(bool(out),"Cannot open output CSV");
        out << "n,rank,depth,digits,setup,trial,security_check,q_primes,log2q_ceil,log2p_ceil,slots,"
               "client_encrypt_ms,baseline_encrypt_ms,rankup_ms,rankup_keygen_ms,client_encode_ms,baseline_encode_ms,"
               "client_error,baseline_error,rankup_error,rankup_delta,client_payload_bytes,baseline_payload_bytes,"
               "rankup_payload_bytes,rankup_key_payload_bytes\n";
        out << std::setprecision(17);
        for (unsigned setup=0;setup<options["--setups"];++setup) {
            // Independent complete key generations; no shared/padded secret components.
            auto ck=client->KeyGen(), sk=server->KeyGen();
            auto t0=Clock::now(); auto rk=RankUpKeyGen(ck.secretKey,sk.secretKey); auto t1=Clock::now();
            double kg=Ms(t0,t1); uint64_t kb=0;
            for (const auto& x:rk->GetAVector()) kb+=Bytes(x);
            for (const auto& x:rk->GetBVector()) kb+=Bytes(x);
            auto trials=options["--trials"], warmup=options["--warmup"];
            for (unsigned it=0;it<warmup+trials;++it) {
                Slots z(n/2);
                for (unsigned j=0;j<n/2;++j)
                    // This fork explicitly clears imaginary input values: benchmark REAL slots.
                    z[j]={0.4*std::sin(0.013*(j+1)+0.1*it+setup),0.0};
                auto a=Clock::now(); auto pc=client->MakeCKKSPackedPlaintext(z); auto b=Clock::now();
                auto ps=server->MakeCKKSPackedPlaintext(z); auto c=Clock::now();
                double ce=Ms(a,b), se=Ms(b,c);
                Ciphertext<DCRTModule> cct,bct; double ct,bt;
                // Alternate order to reduce systematic first-operation bias.
                auto encC=[&]{auto x=Clock::now(); cct=client->Encrypt(ck.publicKey,pc); ct=Ms(x,Clock::now());};
                auto encB=[&]{auto x=Clock::now(); bct=server->Encrypt(sk.publicKey,ps); bt=Ms(x,Clock::now());};
                if(it%2) {encB();encC();} else {encC();encB();}
                auto x=Clock::now(); auto up=RankUp(cct,rk); double ru=Ms(x,Clock::now());
                Require(up->GetCryptoContext()==server && up->GetKeyTag()==sk.secretKey->GetKeyTag(),"Output context/tag mismatch");
                Require(up->GetElements()[1].GetModuleCols()==r && SameBasis(up->GetElements()[1].GetParams(),sp->GetElementParams()),"Output rank/basis mismatch");
                // All decoding and verification are OUTSIDE the measured operations.
                auto vc=Decode(client,ck.secretKey,cct,n/2), vb=Decode(server,sk.secretKey,bct,n/2), vu=Decode(server,sk.secretKey,up,n/2);
                double ec=Error(vc,z), eb=Error(vb,z), eu=Error(vu,z), delta=Error(vu,vc);
                if (std::max({ec,eb,eu})>=1e-5) std::cerr << "errors client="<<ec<<" baseline="<<eb<<" rankup="<<eu<<" delta="<<delta<<" scale="<<cct->GetScalingFactor()<<"\n";
                Require(std::max({ec,eb,eu})<1e-5,"Accuracy check failed (>1e-5)");
                if(it==0) {
                    auto sum=server->EvalAdd(up,bct); auto vs=Decode(server,sk.secretKey,sum,n/2);
                    Slots twice=z; for(auto& q:twice) q*=2.;
                    Require(Error(vs,twice)<2e-5,"Post-switch EvalAdd failed");
                }
                if(it<warmup) continue;
                out << n<<','<<r<<','<<depth<<','<<digits<<','<<setup<<','<<it-warmup<<','
                    <<(toy?"unchecked":"fork_128")<<','<<sp->GetElementParams()->GetParams().size()<<','
                    <<sp->GetElementParams()->GetModulus().GetMSB()<<','<<sp->GetParamsP()->GetModulus().GetMSB()<<','<<n/2<<','
                    <<ct<<','<<bt<<','<<ru<<','<<kg<<','<<ce<<','<<se<<','<<ec<<','<<eb<<','<<eu<<','<<delta<<','
                    <<Bytes(cct)<<','<<Bytes(bct)<<','<<Bytes(up)<<','<<kb<<'\n';
            }
            out.flush(); Require(bool(out),"CSV write failed");
            std::cerr<<"Completed setup "<<setup+1<<'/'<<options["--setups"]<<"\n";
        }
        std::cerr<<"All correctness checks passed. Raw results: "<<file<<"\n";
    } catch (const std::exception& e) {std::cerr<<"ERROR: "<<e.what()<<"\n";return 1;}
}
