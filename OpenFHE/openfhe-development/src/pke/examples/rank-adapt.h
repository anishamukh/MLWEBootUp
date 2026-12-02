// Rank-one to rank-r switching on the MODHE OpenFHE fork.
// This adapter uses the existing KeySwitchMod arithmetic; it does not bootstrap.
#pragma once
#include "openfhe.h"
#include "scheme/ckksmod/ckksmod-cryptoparameters.h"
#include <stdexcept>

namespace rankadapt {
using namespace lbcrypto;
inline void Require(bool ok, const char* message) {
    if (!ok) throw std::invalid_argument(message);
}
inline bool SameBasis(const std::shared_ptr<DCRTModule::Params>& a,
                      const std::shared_ptr<DCRTModule::Params>& b) {
    if (a->GetCyclotomicOrder() != b->GetCyclotomicOrder() ||
        a->GetParams().size() != b->GetParams().size()) return false;
    for (size_t t = 0; t < a->GetParams().size(); ++t)
        if (a->GetParams()[t]->GetModulus() != b->GetParams()[t]->GetModulus() ||
            a->GetParams()[t]->GetRootOfUnity() != b->GetParams()[t]->GetRootOfUnity()) return false;
    return true;
}
inline EvalKey<DCRTModule> RankUpKeyGen(const PrivateKey<DCRTModule>& client,
                                      const PrivateKey<DCRTModule>& server) {
    Require(client && server, "Null secret key");
    const auto& s = client->GetPrivateElement();
    const auto& t = server->GetPrivateElement();
    Require(s.GetModuleRows() == 1 && s.GetModuleCols() == 1, "Source secret must have rank one");
    Require(t.GetModuleRows() > 1 && t.GetModuleCols() == 1, "Target secret must be a rank-r column vector");
    auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSMod>(client->GetCryptoParameters());
    auto sp = std::dynamic_pointer_cast<CryptoParametersCKKSMod>(server->GetCryptoParameters());
    Require(cp && sp, "Use CryptoContextCKKSMod on both sides");
    Require(SameBasis(s.GetParams(), t.GetParams()) &&
            SameBasis(cp->GetParamsQP(), sp->GetParamsQP()), "Client and server Q/P bases must match");
    Require(cp->GetNumPartQ() == sp->GetNumPartQ() &&
            cp->GetNumPerPartQ() == sp->GetNumPerPartQ(), "Decomposition must match");
    // CryptoContext::KeySwitchGen validates that both keys belong to that same
    // context. Here contexts differ in rank, so call the checked scheme adapter.
    return server->GetCryptoContext()->GetScheme()->KeySwitchGen(client, server);
}
// In this fork ApproxModDown updates each contained DCRTPoly but leaves the
// enclosing DCRTModule's basis at QP. Rebuild the module with the actual Q basis.
inline DCRTModule Normalize(const DCRTModule& x,
                            const std::shared_ptr<DCRTModule::Params>& q) {
    DCRTModule y(q, EVALUATION, true, x.GetModuleRows(), x.GetModuleCols());
    for (size_t i = 0; i < x.GetModuleRows(); ++i)
        for (size_t j = 0; j < x.GetModuleCols(); ++j) {
            const auto& poly = x.GetDCRTPolyAt(i * x.GetModuleCols() + j);
            Require(SameBasis(poly.GetParams(), q), "Unexpected physical output basis");
            for (size_t k = 0; k < q->GetParams().size(); ++k)
                y.SetElementAtIndex(i, j, k, x.GetElementAtIndex(i, j, k));
        }
    return y;
}
inline Ciphertext<DCRTModule> RankUp(ConstCiphertext<DCRTModule> in,
                                    const EvalKey<DCRTModule>& rk) {
    Require(in && rk, "Null ciphertext or switching key");
    const auto& v = in->GetElements();
    Require(v.size() == 2 && v[0].GetModuleRows() == 1 && v[0].GetModuleCols() == 1 &&
            v[1].GetModuleRows() == 1 && v[1].GetModuleCols() == 1, "Expected a linear rank-one ciphertext");
    auto server = rk->GetCryptoContext();
    auto sp = std::dynamic_pointer_cast<CryptoParametersCKKSMod>(server->GetCryptoParameters());
    Require(sp && !rk->GetAVector().empty(), "Invalid switching key");
    // This small adapter intentionally supports level-zero ciphertexts only.
    Require(in->GetLevel() == 0 && SameBasis(v[0].GetParams(), sp->GetElementParams()) &&
            SameBasis(v[1].GetParams(), sp->GetElementParams()), "Expected matching level-zero Q bases");
    Require(rk->GetAVector()[0].GetModuleRows() == 1, "Key source rank must be one");
    auto a = v[1];
    a.SetFormat(EVALUATION);
    auto switched = server->GetScheme()->KeySwitchCore(a, rk);
    auto c0 = v[0];
    c0.SetFormat(EVALUATION);
    c0 += Normalize((*switched)[0], v[0].GetParams());
    auto c1 = Normalize((*switched)[1], v[0].GetParams());
    auto out = std::make_shared<CiphertextImpl<DCRTModule>>(server, rk->GetKeyTag(), in->GetEncodingType());
    out->SetElements({std::move(c0), std::move(c1)});
    out->SetLevel(in->GetLevel());
    out->SetNoiseScaleDeg(in->GetNoiseScaleDeg());
    out->SetScalingFactor(in->GetScalingFactor());
    out->SetScalingFactorInt(in->GetScalingFactorInt());
    out->SetSlots(in->GetSlots());
    return out;
}
} // namespace rankadapt
