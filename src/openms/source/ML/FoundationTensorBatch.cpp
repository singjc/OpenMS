// Copyright (c) 2002-present OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#include <OpenMS/ML/FoundationPredictor.h>
#include <OpenMS/ML/FoundationV3Layout.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <string_view>

namespace OpenMS
{
  namespace ML
  {
    namespace
    {
      struct Atom
      {
        int element;
        bool backbone;
        bool aromatic;
        bool donor;
        bool acceptor;
        float pseudo_mass = 0.0F;
      };
      struct Bond { Size source; Size target; float order; };
      struct Graph { std::vector<Atom> atoms; std::vector<Bond> bonds; };

      Atom atom(int element, bool backbone = false, bool aromatic = false, bool donor = false, bool acceptor = false)
      {
        return {element, backbone, aromatic, donor, acceptor, 0.0F};
      }
      void add(Graph& g, int e, bool aromatic = false, bool donor = false, bool acceptor = false)
      {
        g.atoms.push_back(atom(e, false, aromatic, donor, acceptor));
      }
      void bond(Graph& g, Size a, Size b, float order = 1.0F) { g.bonds.push_back({a, b, order}); }
      Graph graph(char aa)
      {
        Graph g{{atom(7, true, false, true, true), atom(6, true), atom(6, true), atom(8, true, false, false, true)},
                {{0, 1, 1.0F}, {1, 2, 1.0F}, {2, 3, 2.0F}}};
        auto c = [&]() { add(g, 6); return g.atoms.size() - 1; };
        auto o = [&]() { add(g, 8, false, true, true); return g.atoms.size() - 1; };
        auto oa = [&]() { add(g, 8, false, false, true); return g.atoms.size() - 1; }; // acceptor-only carbonyl/carboxyl O
        switch (aa)
        {
          case 'G': break;
          case 'A': { auto x = c(); bond(g, 1, x); break; }
          case 'V': { auto x=c(), y=c(), z=c(); bond(g,1,x); bond(g,x,y); bond(g,x,z); break; }
          case 'L': { auto x=c(), y=c(), z=c(), w=c(); bond(g,1,x); bond(g,x,y); bond(g,y,z); bond(g,y,w); break; }
          case 'I': { auto x=c(), y=c(), z=c(), w=c(); bond(g,1,x); bond(g,x,y); bond(g,x,z); bond(g,y,w); break; }
          case 'S': { auto x=c(), y=o(); bond(g,1,x); bond(g,x,y); break; }
          case 'T': { auto x=c(), y=o(), z=c(); bond(g,1,x); bond(g,x,y); bond(g,x,z); break; }
          case 'C': { auto x=c(); add(g,16,false,true,true); auto y=g.atoms.size()-1; bond(g,1,x); bond(g,x,y); break; }
          case 'M': { auto x=c(), y=c(); add(g,16,false,false,true); auto z=g.atoms.size()-1; auto w=c(); bond(g,1,x); bond(g,x,y); bond(g,y,z); bond(g,z,w); break; }
          case 'D': { auto x=c(), y=c(); auto z=oa(), w=oa(); bond(g,1,x); bond(g,x,y); bond(g,y,z,2); bond(g,y,w); break; }
          case 'E': { auto x=c(), y=c(), z=c(); auto u=oa(), v=oa(); bond(g,1,x); bond(g,x,y); bond(g,y,z); bond(g,z,u,2); bond(g,z,v); break; }
          case 'N': { auto x=c(), y=c(); auto z=oa(); add(g,7,false,true,true); auto w=g.atoms.size()-1; bond(g,1,x); bond(g,x,y); bond(g,y,z,2); bond(g,y,w); break; }
          case 'Q': { auto x=c(), y=c(), z=c(); auto u=oa(); add(g,7,false,true,true); auto v=g.atoms.size()-1; bond(g,1,x); bond(g,x,y); bond(g,y,z); bond(g,z,u,2); bond(g,z,v); break; }
          case 'K': { Size p=1; for (int i=0;i<4;++i) { auto x=c(); bond(g,p,x); p=x; } add(g,7,false,true,true); bond(g,p,g.atoms.size()-1); break; }
          case 'R': { auto x=c(), y=c(), z=c(); add(g,7,false,true,true); auto n1=g.atoms.size()-1; auto cz=c(); add(g,7,false,true,true); auto n2=g.atoms.size()-1; add(g,7,false,true,true); auto n3=g.atoms.size()-1; for (auto [a,b] : std::array<std::pair<Size,Size>,5>{{{1,x},{x,y},{y,z},{z,n1},{n1,cz}}}) bond(g,a,b); bond(g,cz,n2,1.5F); bond(g,cz,n3,1.5F); break; }
          case 'H': { auto x=c(); add(g,6,true); auto y=g.atoms.size()-1; add(g,7,true,true,true); auto n1=g.atoms.size()-1; add(g,6,true); auto z=g.atoms.size()-1; add(g,7,true,true,true); auto n2=g.atoms.size()-1; add(g,6,true); auto w=g.atoms.size()-1; bond(g,1,x); bond(g,x,y); bond(g,y,n1,1.5F); bond(g,n1,z,1.5F); bond(g,z,n2,1.5F); bond(g,n2,w,1.5F); bond(g,w,y,1.5F); break; }
          case 'F': case 'Y': { auto x=c(); std::array<Size,6> ring{}; for(auto& r:ring){add(g,6,true); r=g.atoms.size()-1;} bond(g,1,x); bond(g,x,ring[0]); for(Size i=0;i<6;++i) bond(g,ring[i],ring[(i+1)%6],1.5F); if(aa=='Y'){auto y=o(); bond(g,ring[3],y);} break; }
          case 'W': { auto x=c(); std::array<Size,7> r{}; for(auto& q:r){add(g,6,true);q=g.atoms.size()-1;} add(g,7,true,true,true); auto n=g.atoms.size()-1; bond(g,1,x); bond(g,x,r[0]); for(auto [a,b]:std::array<std::pair<Size,Size>,9>{{{r[0],r[1]},{r[1],n},{n,r[2]},{r[2],r[3]},{r[3],r[0]},{r[3],r[4]},{r[4],r[5]},{r[5],r[6]},{r[6],r[2]}}}) bond(g,a,b,1.5F); break; }
          case 'P': { auto x=c(), y=c(), z=c(); bond(g,1,x); bond(g,x,y); bond(g,y,z); bond(g,z,0); break; }
          default: g.atoms.clear(); g.bonds.clear(); break;
        }
        return g;
      }
      int token(char aa) { const std::string_view v="ACDEFGHIKLMNPQRSTVWY"; auto p=v.find(aa); return p == std::string_view::npos ? 0 : static_cast<int>(p+1); }
      float feature(const Atom& a, Size i, bool nterm, bool cterm)
      {
        static constexpr std::array<float,7> z{{6,7,8,16,34,15,0}};
        static constexpr std::array<float,7> mass{{12.011F,14.007F,15.999F,32.06F,78.971F,30.974F,0}};
        static constexpr std::array<float,7> en{{2.55F,3.04F,3.44F,2.58F,2.55F,2.19F,0}};
        static constexpr std::array<float,7> val{{4,3,2,2,2,5,1}};
        Size e = 6;
        switch (a.element) { case 6:e=0;break; case 7:e=1;break; case 8:e=2;break; case 16:e=3;break; case 34:e=4;break; case 15:e=5;break; default:break; }
        switch (i) { case 0:return z[e]/34; case 1:return mass[e]/80; case 2:return en[e]/4; case 3:return val[e]/5; case 4:return 0; case 5:return a.aromatic; case 6:return a.donor; case 7:return a.acceptor; case 8:return a.backbone; case 9:return !a.backbone; case 10:return a.element==0 ? std::clamp(a.pseudo_mass/200.0F,-2.0F,2.0F):0; default:return nterm?1.0F:(cterm?-1.0F:0.0F); }
      }
      int unimod(const ResidueModification* m)
      {
        if (!m) return 0;
        const Int id = m->getUniModRecordId();
        if (id > 0) return id;
        const auto& s = m->getId();
        if (s == "Acetyl") return 1;
        if (s == "Carbamidomethyl") return 4;
        if (s == "Deamidated") return 7;
        if (s == "Oxidation") return 35;
        return 0;
      }
      std::optional<Size> sideChain(const Graph& g, int element, bool last = false)
      {
        std::optional<Size> found;
        for (Size i = 0; i < g.atoms.size(); ++i) if (g.atoms[i].element == element && !g.atoms[i].backbone) { found = i; if (!last) break; }
        return found;
      }
      void acetylate(Graph& g, Size n)
      {
        g.atoms[n].acceptor = false;
        add(g, 6); const Size c = g.atoms.size() - 1;
        add(g, 8, false, false, true); const Size o = g.atoms.size() - 1;
        add(g, 6); const Size m = g.atoms.size() - 1;
        bond(g, n, c); bond(g, c, o, 2); bond(g, c, m);
      }
      void addPseudo(Graph& g, float mass)
      {
        add(g, 0); g.atoms.back().pseudo_mass = mass; bond(g, 1, g.atoms.size() - 1);
      }
      /// Mirrors Redeem exact_graph_modification + apply_exact_modification; false => pseudo-mass fallback.
      bool applyExact(Graph& g, char aa, int id, char site)
      {
        if (site == 'R' && id == 4 && aa == 'C')
        {
          const auto s = sideChain(g, 16); if (!s) return false;
          add(g, 6); const Size m = g.atoms.size() - 1;
          add(g, 6); const Size c = g.atoms.size() - 1;
          add(g, 8, false, false, true); const Size o = g.atoms.size() - 1;
          add(g, 7, false, true, false); const Size n = g.atoms.size() - 1;
          bond(g, *s, m); bond(g, m, c); bond(g, c, o, 2); bond(g, c, n);
          return true;
        }
        if (site == 'R' && id == 35 && aa == 'M')
        {
          const auto s = sideChain(g, 16); if (!s) return false;
          add(g, 8, false, false, true); bond(g, *s, g.atoms.size() - 1);
          return true;
        }
        if (site == 'R' && id == 7 && (aa == 'N' || aa == 'Q'))
        {
          const auto n = sideChain(g, 7); if (!n) return false;
          auto& x = g.atoms[*n]; x.element = 8; x.aromatic = false; x.donor = false; x.acceptor = true; x.pseudo_mass = 0.0F;
          return true;
        }
        if (site == 'N' && id == 1)
        {
          if (g.atoms.empty() || g.atoms[0].element != 7) return false;
          acetylate(g, 0); return true;
        }
        if (site == 'R' && id == 1 && aa == 'K')
        {
          const auto n = sideChain(g, 7, true); if (!n) return false;
          acetylate(g, *n); return true;
        }
        return false;
      }
    }

    FoundationInput FoundationTensorBatch::toFoundationInput() const
    {
      constexpr Size context_tensor_count = 8;
      const Size atom_count = batch_size * max_sequence_len * max_atoms_per_residue;
      const Size residue_count = batch_size * max_sequence_len;
      if (context_tensors.size() != context_tensor_count || batch_size == 0 || max_sequence_len == 0 || max_atoms_per_residue == 0 || atom_feature_dim == 0 || atom_features.size() != atom_count * atom_feature_dim || adjacency.size() != atom_count * max_atoms_per_residue || atom_mask.size() != atom_count || residue_ids.size() != residue_count || residue_mask.size() != residue_count || std::any_of(context_tensors.begin(), context_tensors.end(), [this](const FoundationTensor& t){ return t.shape.empty() || t.shape.front() != static_cast<int64_t>(batch_size); })) throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "FoundationTensorBatch shape or explicit context contract is incomplete.");
      FoundationInput input; input.tensors.reserve(13);
      input.tensors.push_back({{static_cast<int64_t>(batch_size),static_cast<int64_t>(max_sequence_len),static_cast<int64_t>(max_atoms_per_residue),static_cast<int64_t>(atom_feature_dim)},FoundationTensorDType::FLOAT32,atom_features});
      input.tensors.push_back({{static_cast<int64_t>(batch_size),static_cast<int64_t>(max_sequence_len),static_cast<int64_t>(max_atoms_per_residue),static_cast<int64_t>(max_atoms_per_residue)},FoundationTensorDType::FLOAT32,adjacency});
      input.tensors.push_back({{static_cast<int64_t>(batch_size),static_cast<int64_t>(max_sequence_len),static_cast<int64_t>(max_atoms_per_residue)},FoundationTensorDType::FLOAT32,atom_mask});
      input.tensors.push_back({{static_cast<int64_t>(batch_size),static_cast<int64_t>(max_sequence_len)},FoundationTensorDType::UINT32,residue_ids});
      input.tensors.push_back({{static_cast<int64_t>(batch_size),static_cast<int64_t>(max_sequence_len)},FoundationTensorDType::FLOAT32,residue_mask});
      input.tensors.insert(input.tensors.end(), context_tensors.begin(), context_tensors.end()); return input;
    }
    bool FoundationTensorBridgeResult::hasValue() const { return std::holds_alternative<FoundationTensorBatch>(value); }
    const FoundationTensorBatch& FoundationTensorBridgeResult::batch() const { if (!hasValue()) throw Exception::IllegalArgument(__FILE__,__LINE__,OPENMS_PRETTY_FUNCTION,"Foundation AASequence bridge did not produce tensors."); return std::get<FoundationTensorBatch>(value); }
    FoundationTensorBridgeError FoundationTensorBridgeResult::error() const { if (hasValue()) throw Exception::IllegalArgument(__FILE__,__LINE__,OPENMS_PRETTY_FUNCTION,"Foundation AASequence bridge has no error."); return std::get<FoundationTensorBridgeError>(value); }

    FoundationTensorBridgeResult foundationTensorBatchFromAASequences(const std::vector<OpenMS::AASequence>& peptides)
    {
      if (peptides.empty()) return FoundationTensorBridgeResult{{FoundationTensorBridgeError::ExplicitContextTensorsRequired}};
      constexpr Size l=FoundationV3::MAX_SEQUENCE_LENGTH, a=FoundationV3::MAX_ATOMS_PER_RESIDUE, f=FoundationV3::ATOM_FEATURE_DIMENSION; FoundationTensorBatch out; out.batch_size=peptides.size(); out.max_sequence_len=l; out.max_atoms_per_residue=a; out.atom_feature_dim=f; out.atom_features.assign(peptides.size()*l*a*f,0); out.adjacency.assign(peptides.size()*l*a*a,0); out.atom_mask.assign(peptides.size()*l*a,0); out.residue_ids.assign(peptides.size()*l,0); out.residue_mask.assign(peptides.size()*l,0);
      for (Size b=0;b<peptides.size();++b) { const auto& p=peptides[b]; if (p.size()>l) throw Exception::IllegalArgument(__FILE__,__LINE__,OPENMS_PRETTY_FUNCTION,"peptide exceeds Foundation maximum length"); for(Size r=0;r<p.size();++r){ const auto& res=p.getResidue(r); const char aa=res.getOneLetterCode()[0]; Graph g=graph(aa); if(g.atoms.empty()||g.atoms.size()>a) throw Exception::IllegalArgument(__FILE__,__LINE__,OPENMS_PRETTY_FUNCTION,"unsupported or oversized Foundation residue graph"); std::vector<std::pair<const ResidueModification*,char>> mods; // 'N','R','C' attachment site, Redeem order: N-term, residue, C-term
        if(r==0&&p.hasNTerminalModification()) mods.emplace_back(p.getNTerminalModification(),'N');
        if(res.getModification()) mods.emplace_back(res.getModification(),'R');
        if(r+1==p.size()&&p.hasCTerminalModification()) mods.emplace_back(p.getCTerminalModification(),'C');
        for(const auto& [mod,site]:mods) if(!applyExact(g,aa,unimod(mod),site)) addPseudo(g,static_cast<float>(mod->getDiffMonoMass()));
        if(g.atoms.size()>a) throw Exception::IllegalArgument(__FILE__,__LINE__,OPENMS_PRETTY_FUNCTION,"modified Foundation residue graph exceeds atom slots");
        out.residue_ids[b*l+r]=token(aa); out.residue_mask[b*l+r]=1; for(Size i=0;i<g.atoms.size();++i){const Size base=(((b*l+r)*a+i)*f);out.atom_mask[(b*l+r)*a+i]=1;for(Size k=0;k<f;++k)out.atom_features[base+k]=feature(g.atoms[i],k,r==0,r+1==p.size());} const Size adj=(b*l+r)*a*a; for(Size i=0;i<g.atoms.size();++i)out.adjacency[adj+i*a+i]=1; for(const auto& e:g.bonds){out.adjacency[adj+e.source*a+e.target]=e.order;out.adjacency[adj+e.target*a+e.source]=e.order;}}
      }
      return FoundationTensorBridgeResult{{out}};
    }
      std::vector<FoundationTensor> foundationContextTensors(const std::vector<FoundationContext>& contexts)
    {
      if (contexts.empty()) throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Foundation context batch must be non-empty.");
      const std::vector<int64_t> shape{static_cast<int64_t>(contexts.size())};
      std::vector<FoundationTensor> out(FoundationV3::CONTEXT_TENSOR_COUNT);
      std::vector<uint32_t> instrument_ids;
      std::array<std::vector<float>, FoundationV3::CONTEXT_TENSOR_COUNT> f;
      using F = FoundationV3::ContextField;
      const auto at = [](F field) { return static_cast<Size>(field); };
      for (const FoundationContext& c : contexts)
      {
        instrument_ids.push_back(c.instrument_id.value_or(0U));
        // Id 0 is the learned "unknown" instrument; Redeem training marks it absent.
        f[at(F::InstrumentPresent)].push_back(c.instrument_id.value_or(0U) > 0U ? 1.0F : 0.0F);
        f[at(F::Charge)].push_back(static_cast<float>(c.charge.value_or(0.0)));
        f[at(F::ChargePresent)].push_back(c.charge ? 1.0F : 0.0F);
        f[at(F::PrecursorMz)].push_back(static_cast<float>(c.precursor_mz.value_or(0.0)));
        f[at(F::PrecursorMzPresent)].push_back(c.precursor_mz ? 1.0F : 0.0F);
        f[at(F::Nce)].push_back(static_cast<float>(c.nce.value_or(0.0)));
        f[at(F::NcePresent)].push_back(c.nce ? 1.0F : 0.0F);
      }
      for (Size i = 0; i < out.size(); ++i)
      {
        out[i].shape = shape;
        if (i == at(F::InstrumentIds)) { out[i].dtype = FoundationTensorDType::UINT32; out[i].values = instrument_ids; }
        else { out[i].dtype = FoundationTensorDType::FLOAT32; out[i].values = std::move(f[i]); }
      }
      return out;
    }

    void denormalizeFoundationPrediction(FoundationPrediction& prediction, const FoundationTargetNormalization& n)
    {
      for (float& v : prediction.retention_times) v = static_cast<float>(v * n.rt_standard_deviation + n.rt_mean);
      for (float& v : prediction.collision_cross_sections) v = static_cast<float>(v * n.ccs_standard_deviation + n.ccs_mean);
    }
  }
}
