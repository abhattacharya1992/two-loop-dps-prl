#!/usr/bin/env python3
"""Export the result-independent convention and explicit missing-ME register.

Reads only newly generated check files in this directory.  No endpoint
coefficient is an input or output.  This is an independent convention proposal;
joint agreement with an absent scalar-channel record cannot be certified.
"""
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent

record={
 'record_id':'complementary-common-conventions-20261130-v1',
 'classification':'Independent result-independent definition record; not an evaluated matching identity.',
 'provenance':{
   'authorized_project_input':'../input/blind_dps',
   'forbidden_incident_read':False,'prior_memory_or_conversation_read':False,
   'project_manuscript_repository_or_target_coefficient_read':False,
   'scalar_endpoint_calculation_repeated':False,'unblind_received':False,
   'external_sources_opened_exactly':['https://arxiv.org/pdf/hep-ph/9302240','https://arxiv.org/pdf/2110.02978'],
   'external_source_scope':'Only standard operator/current/Wilson definitions and local counterterms. No endpoint matching result is imported.'},
 'scalar_joint_validation':{'scalar_record_supplied':False,'status':'AWAITING INPUT; independent record is not a joint convention agreement.'},
 'kinematics':{
   'signature':'+---','d':'4-2*eps','D_transverse':'d-2',
   'P2':'0','R2':'0','P_dot_R':'1',
   'n':'sqrt(2)*P','nbar':'sqrt(2)*R','n_dot_nbar':'2',
   'momentum':'k=kplus*P+kminus*R+kperp; kplus=k.R; kminus=k.P',
   'square':'k^2=2*kplus*kminus-bold(kperp)^2',
   'full_transverse_metric':'gperp=g-P*R-R*P; trace(gperp)=D',
   'positive_transverse_metric':'hperp=-gperp on transverse vectors',
   'epsilon':'epsilon^(0123)=+1, epsilon_(0123)=-1; all epsilon indices in physical four-space',
   'bar_hat':'g=barg+hatg; tr(barg)=4; tr(hatg)=d-4; barg*hatg=0',
   'endpoint_parameter':'lambda=|qT|/Qhard, fixed hard invariants before expansion',
   'tau':'Original-coordinate Abel regulator exp(-tau*z^2), tau>0; never a power-counting parameter.'},
 'fields':{
   'fourier':'Phi(x)=integral d^d k/(2*pi)^d exp(-i*k.x) Phi(k)',
   'covariant_derivative':'D_mu=partial_mu-i*g_s*A_mu^a*t^a',
   'quark_projectors':{'P_n':'slash(P)*slash(R)/2 = slash(n)*slash(nbar)/4',
      'P_nbar':'slash(R)*slash(P)/2','identities':'P_n^2=P_n; P_nbar^2=P_nbar; P_n*P_nbar=0; P_n+P_nbar=1',
      'xi_n':'P_n*psi_n','bar_xi_n':'bar(psi_n)*P_nbar',
      'xi_nbar':'P_nbar*psi_nbar','bar_xi_nbar':'bar(psi_nbar)*P_n',
      'propagator_projection':'P_n*slash(k)*P_nbar=kplus*slash(P)'},
   'quark_building_block':'chi_n=W_n^dagger*xi_n; bar(chi_n)=bar(xi_n)*W_n; swap P,R for nbar',
   'gluon_building_block':'B_nperp^lambda=(1/g_s)*W_n^dagger*iD_perp^lambda*W_n',
   'B1':'Pi_n^(lambda mu)(k)=gperp^(lambda mu)-kperp^lambda R^mu/(R.k+i*rho)',
   'B2_ordered_T1T2':'g_s*T^a*T^b*[-gperp^(lambda mu)*R^nu/[w2]+R^mu*gperp^(lambda nu)/[w1]+R^mu*R^nu*((k1+k2)perp^lambda/([w1+w2]*[w2])-k2perp^lambda/([w1]*[w2]))]',
   'B2_rule_completion':'Add simultaneous (1,mu,a)<->(2,nu,b). [wi]=wi+i*rhoi, [w1+w2]=w1+w2+i*(rho1+rho2). Retain all derivative terms.',
   'chi_Wdagger_terms':'Wdagger^(1)=+g_s R.A1/[w1]; ordered T1T2 coefficient Wdagger^(2)=g_s^2 (R.A1)(R.A2)/([w1+w2]*[w1]).',
   'quark_stripped_hard_Wilson':'Actual hard operator vertex is +i*g_s*g_1*Gamma_1*R^lambda/(z+i*rho). Supplied radiative hard convention is -i*g_s*g_1*H, so H_W^lambda=-R^lambda*Gamma_1/(z+i*rho).',
   'basis':'Retain complete open d-dimensional spinor/Lorentz tensors. Evanescents E=O-P4(O) are tracked separately; P4 sets hats to zero only after full subtraction. No finite evanescent basis shift or d-dimensional Fierz reduction is implicit.'},
 'wilson_lines':{
   'collinear_n':'W_n(x)=P exp[i*g_s integral_-infty^0 ds R.A_n(x+sR)]',
   'collinear_nbar':'Swap P and R in W_n',
   'soft_n':'Y_P(x)=P exp[i*g_s integral_-infty^0 ds P.A_s(x+sP)]',
   'soft_nbar':'Y_R(x)=P exp[i*g_s integral_-infty^0 ds R.A_s(x+sR)]',
   'incoming_prescription':'Damp each insertion by exp(rho_i*s), rho_i>0. Fourier e^(-ikx) gives [v.k]=v.k+i*rho_i. Ordered partial sums have additive widths. Hermitian-conjugate line is anti-path-ordered.',
   'one_exchange_regulator':'Exactly one R_eta(ell) per original exchanged momentum label, not one full factor per endpoint.',
   'BPS_soft_network':'For a quark hard bilinear use bar(chi_nbar0) Gamma (Y_R^dagger Y_P) chi_n0. The opposite-flow bilinear uses Y_P^dagger Y_R. For gluons replace fundamental Ys by adjoint Ys. Keep time ordering and transverse positions.',
   'open_color_network':'Two hard insertions carry separate soft matrices at b1,b2; do not replace their time-ordered matrix element by the identity or by two independent scalars.'},
 'color_and_spin':{
   'group':'SU(Nc), Tr(t^a*t^b)=T_F*delta_ab, T_F=1/2, C_F=(Nc^2-1)/(2*Nc), C_A=Nc, N_A=Nc^2-1',
   'adjoint_generator':'(T_adj^A)_(BC)=-i*f^(ABC)',
   'external_color':'Keep a,b open. Singlet projection delta_ab/sqrt(N_A) only if requested; color averaging belongs to squared amplitude and is absent here.',
   'hard_quark_color':'Unnormalized delta_ij at each colorless hard current. Normalized singlet delta_ij/sqrt(Nc) requires coefficient multiplied by sqrt(Nc).',
   'hard_gluon_color':'Unnormalized delta_AB at each hard two-gluon operator. Normalized singlet delta_AB/sqrt(N_A) requires coefficient multiplied by sqrt(N_A).',
   'transverse_identity':'gperp^mu_alpha*gperp^nu_beta on open amplitude indices; no factor 1/D and no helicity average.',
   'if_unpolarized_squared_amplitude':'Use -gperp^(mu nu)/D in CDR, or physical -bargperp^(mu nu)/2 in HV with an explicit conversion. Never mix these during matching.',
   'quark_source_color':['C_F*T_F*delta_ab','(C_F-C_A/2)*T_F*delta_ab','(C_A/2)*T_F*delta_ab'],
   'pseudoscalar_source_color':'C_A^2*delta_(a,a_prime), with source-channel weights (1,-1/2,-1/2) and quartic weight 3/2'},
 'glauber':{
   'region':'ellplus~lambda^2*Qhard, ellminus~lambda^2*Qhard, |ellperp|~lambda*Qhard',
   'quark_charge_n':'j_n,q^A=bar(chi_n)*slash(R)*t^A*chi_n; j_nbar,q^A=bar(chi_nbar)*slash(P)*t^A*chi_nbar',
   'gluon_charge_n':'j_n,g^A=(1/2)*hperp_(lambda tau)*B_n^(B lambda)*(T_adj^A)_(BC)*i R.bidirectional_partial B_n^(C tau); swap P,R for nbar',
   'charge_normalization':'<p_prime,color_b,pol_prime|j_n^A|p,color_c,pol>=(pplus+pprimeplus)*(T_R^A)_(bc)*physical_spin_overlap at LP; forward quark current is 2*pplus.',
   'zero_soft_operator':'L_G^(0)=-g_s^2*(j_n,q+j_n,g)^A*(1/bold(Pperp)^2)*(j_nbar,q+j_nbar,g)^A',
   'tree_matching':'iM_QCD=i*g_s^2/(ell^2+i*delta) J_n.J_nbar -> -i*g_s^2/(ellperp^2-i*delta)*j_n*j_nbar; insertion iL_G gives precisely this.',
   'conventional_n_currents':'If O_n=bar(chi_n)*slash(nbar)/2*t^A*chi_n=j_n/sqrt(2), coefficient is -2*g_s^2=-8*pi*alpha_s divided by positive transverse square. If both currents use slash(R)/2 and slash(P)/2, coefficient is -4*g_s^2.',
   'soft_completion_definition':'Use the background-soft, gauge-fixed Yang-Mills Hessian K_s for the Glauber field, from (1/2) a_G K_s a_G + g_s a_G.(P*j_n+R*j_nbar). Define L_G[A_s] as the cross-beam LP part of -(g_s^2/2) j.K_s^{-1}.j with incoming soft Wilson-dressed currents and the original regulator. K_s[A_s=0]=-(ell^2+i*delta)g; its expansion fixes tree soft attachments. Ghost determinant and loop corrections are separate matrix elements.',
   'tree_normalization_status':'Derived, including sign. This does not evaluate a loop Glauber matrix element or establish soft/Glauber cancellation.'},
 'measures_and_phases':{
   'S_matrix':'S=1+iT; displayed full graph product computes iM.',
   'loop_measure':'integral d^d k/(2*pi)^d, with original Minkowski contours; no extra 1/i is hidden.',
   'quark_variables':'Q=p+ell; Qplus=x-sigma, Qminus=(u+v)/2; ellplus=z, ellminus=v/2',
   'quark_jacobian':'d^d Q d^d ell=(1/4) d sigma du dz dv d^D K d^D L',
   'gluon_TaskI_jacobian':'d^d Q d^d ell=dx du1 dz du2 d^D K d^D L; u=2u1, v=2u2 restores factor1/4 in quark coordinates.',
   'fermion_propagator':'i*slash(k)/(k^2+i*delta)','gluon_propagator':'-i*g_mu_nu*delta_ab/(k^2+i*delta)',
   'qg_vertex':'i*g_s*t^a*gamma_mu','three_gluon_vertex':'g_s*f^(abc)*V^(mu nu rho)(p,q,r), all momenta incoming',
   'closed_fermion_loop':'-1 per closed loop','neutral_current_interaction':'L_Z=+g_i*Z_i_mu*bar(q)*Gamma_i^mu*q',
   'external_source_dimension_convention':'Hard Z_i and A insertions are nondynamical physical sources of mass dimension1; g_i is dimensionless and c_A has dimension-1. No hidden mu^eps or a_s is included in c_A. Canonically d-dimensional hard-boson fields require an explicit source/coefficient conversion.',
   'quark_sewn_phase':'iM_six=-i*g_s^4*g_1*g_2*sum_color integral N_(rho,kappa)/D, with N exactly supplied Q.22-Q.23.',
   'pseudoscalar_sewn_phase':'iM_A=+i*g_s^4*c_A1*c_A2*C_A^2*delta_(a,a_prime) integral I_A.',
   'multiplicities':'No beam reflection, loop-orientation partner, flavor sum, identical-particle or external-state averaging is hidden in these one-representative factors.',
   'schwinger':'1/(k^2+i*delta)=-i integral_0^infty ds exp[i*s*k^2-delta*s]',
   'transverse_gaussian':'(-i)^D/(4*pi)^D times U^(-D/2), branch exp(-i*pi*D/2)',
   'QT13':'Use the finite-tau original-coordinate generating functional before all source derivatives.',
   'QT18_phase':'(-i)^(N+D)*exp(i*pi*eta/4)*exp[-i*pi*(N-d+eta/2)/2]=(-1)^(N+1); N5:+,N6:-,N7:+'},
 'regulators_and_renormalization':{
   'original_causal':'Every original quadratic propagator k^2+i*delta has the same finite delta>0. Algebra-generated poles inherit their widths; repeated denominators are powers of that same propagator.',
   'rapidity':'R_eta(ell)=(nu/|ell.R-ell.P|)^eta; original physical ell is never reassigned to a newly soft momentum.',
   'quark_rapidity':'(2*nu)^eta*|v-2*z|^(-eta)',
   'Abel':'exp(-tau*z^2) with original z and tau>0 independent of all sources. After integrating variables, differentiate z_J in exp(-tau*z_J^2) and in B_tau.',
   'coupling':'a_s=alpha_s/(4*pi); a_s0=mu^(2*eps)*S_eps^(-1)*Z_alpha*a_s, S_eps=(4*pi)^eps*exp(-gamma_E*eps)',
   'Zalpha':'1-beta_0*a_s/eps+O(a_s^2)','beta0':'11*C_A/3-4*T_F*n_f/3',
   'operator_Z_direction':'O_R=Z_O*O_B, coefficient column satisfies C_B=Z_O^T*C_R.',
   'minimal_rapidity':'K_eta extracts every negative eta power at generic eps from the integrated, overlap-completed graph sum. Its coefficient is a meromorphic eps function; no eps expansion is performed first. No finite rapidity term is subtracted.',
   'UV_MSbar':'After rapidity subtraction use the UV forest and minimal eps-pole subtraction with S_eps fixed above; IR poles are not relabeled as UV. Keep delta finite when isolating local UV poles.',
   'finite_ev_terms':'Keep evanescent numerators, O(eps) local factors, local distributions, and regulator-conversion terms until the other integrations and pole operations are finished.',
   'mandatory_ordering_constraints':['Keep delta,tau,rho positive and sources nonzero in the defining integrand.','Apply ordered numerator derivatives and finite-width inverse-propagator identities before removing tau or delta.','Build every original-coordinate region/overlap term and combine causal poles before separate boundary values.','Integrate in a convergence domain or meromorphically continue with branches fixed by delta>0.','Minimal rapidity subtraction is at generic eps; an eps expansion may not precede extraction of eta poles.','UV-MSbar forests can be isolated at fixed infrared regulators; retain the full physical/evanescent basis.','The incoming rho boundary and original-coordinate tau Abel boundary require the relevant summed distributions; finite-tau QT.13 is retained wherever its boundary is unproved.','The original delta boundary must be established on combined causal expressions. An eta->0-at-fixed-delta chart result is recorded as that ordered chart and is not equated with the physical delta boundary without a comparison.','The fixed-hard-invariant LP/nonanalytic lambda boundary requires inherited regulator scalings and justified exchanges with delta,tau,eta,eps.'],
   'limit_status':'Only the stated partial ordering constraints are fixed. No universal total ordering or commutation of delta,tau,eta,eps,lambda is asserted. Missing graph/forest limit comparisons remain explicitly unperformed; the convention never defines an endpoint to be zero by selecting a convenient order.'},
 'local_distributions':{
   'simple_pole':'1/(x+i0)=PV(1/x)-i*pi*delta(x)',
   'higher_pole':'1/(x+i0)^n=Pf(1/x^n)+i*pi*(-1)^n*delta^(n-1)(x)/(n-1)!',
   'inverse_propagator':'k^2/(k^2+i*delta)=1-i*delta/(k^2+i*delta), at finite delta before endpoint limits',
   'plus_endpoint':'On [0,1], x^(-1+a*eta+b*eps)=delta(x)/(a*eta+b*eps)+sum_n (a*eta+b*eps)^n/n! [log(x)^n/x]_+; actual physical endpoints and supports must be transported first.',
   'transverse_contact':'Fourier integral d^D q/(2*pi)^D exp(i*q.b) q^(multiindex)=(-i*d/db)^(multiindex) delta^D(b). Separate contact distributions from b!=0 nonanalytic terms.',
   'infinity':'Retain polynomial longitudinal pieces and the -i*a_minus1/2 semicircle term where applicable. Analytic scaleless sums do not assign separate original/overlap contacts.'},
 'ordered_regions':{
   'scalings_kplus_kminus_kT':{'C_n':'(1,lambda^2,lambda)','C_nbar':'(lambda^2,1,lambda)','S':'(lambda,lambda,lambda)','G':'(lambda^2,lambda^2,lambda)','U':'(lambda^2,lambda^2,lambda^2)'},
   'routing':'Identify each pinching momentum from the original graph, including shifted momenta Q,p,r,m,h,ell etc. A single label ell is not a complete region census.',
   'expansion':'T_R acts on the complete original numerator, denominators, momentum conservation, regulator, Abel factor and test functions. It does not replace the physical regulator argument.',
   'nested_forest_order':'Larger region first, smaller region last: T_small*T_large*I. Keep ordered products; no commutativity is assumed.',
   'defined_single_collinear_priority':'For an agreed C graph with S,G,U overlaps: C_sub=(1-T_U)(1-T_G)(1-T_S)T_C I. This is an explicit ordering convention, not proof that these are all pinch surfaces.',
   'expanded_single_collinear_forest':['T_C','-T_S T_C','-T_G T_C','+T_G T_S T_C','-T_U T_C','+T_U T_S T_C','+T_U T_G T_C','-T_U T_G T_S T_C'],
   'two_loop_forests':'Include compatible nested/disjoint pinch subgraphs for both independent loop variables and inverse-propagator descendants; each ordered forest carries (-1)^number_of_subtractions. Keep graph-specific overlap matrix elements until evaluated.',
   'no_zero_assumption':'Do not replace T_G T_S, T_U T_G or any transverse/longitudinal-infinity contact by zero from scalelessness, C symmetry, a fixed-interior limit or a scalar-channel result.'},
 'axial_and_pseudoscalar':{
   'gamma5':'gamma5=+i*gamma^0*gamma^1*gamma^2*gamma^3=-i/4!*epsilon_(mu nu rho sigma)*bargamma^mu*bargamma^nu*bargamma^rho*bargamma^sigma for epsilon^(0123)=+1 and (+---); anticommutes with bargamma and commutes with hatgamma',
   'supplied_prose_sign_correction':'The supplied executable quark matrices use gamma5=+i gamma0 gamma1 gamma2 gamma3, while the supplied covariant prose formula uses +i epsilon_lower gamma_upper^4/4!. With the supplied gluon epsilon^(0123)=+1 these cannot both hold. This record retains the executable gamma5 and epsilon^(0123), hence the covariant coefficient is -i. Relative anomaly/mixing signs are defined by this explicit choice.',
   'physical_axial_vertex':'Gamma_A^rho=bargamma^rho*gamma5 = (1/2)[gamma^rho,gamma5] for physical rho',
   'clifford_order':'Use the exact six supplied Q.23 words; transpose/reverse them to generate orientation partners, never move Gamma1 or Gamma2 through d-dimensional slashes.',
   'new_local_Z5':'1-4*C_F*a_s+O(a_s^2), derived by formal h=d-4 Clifford algebra and the local UV pole in formal_axial_algebra.py',
   'finite_current_insertions':'At two total loops on the one-loop gg->J1J2 amplitude insert -4*C_F*a_s per axial current: VV0,VA/AV -4,AA -8 times corresponding one-loop open tensor.',
   'reverse_orientation':'C gamma_mu^T C^-1=-gamma_mu; C(Gamma_A)^T C^-1=+Gamma_A. Quark-source color reversal +; parent commutator source color reversal -; combined parity is VV+,VA/AV-,AA+ for each six-graph partner after consistent routing.',
   'singlet_family':'At two total loops include two separate AVV fermion triangles linked by a gluon for AA when axial flavor traces are nonzero. They are absent from the six single-loop words. Vector triangle gives zero by charge conjugation. Matrix elements not evaluated.',
   'OG':'G^a_mu_nu*Gtilde^(a mu nu), Gtilde^(mu nu)=epsilon^(mu nu rho sigma)*G_rho_sigma/2; no a_s factor',
   'OJ':'partial_mu sum_f bar(q_f)*bargamma^mu*gamma5*q_f',
   'effective_interaction':'L_A=-(A/4)*(c_G*OG+c_J*OJ). Supplied c_A=c_G and tree c_J=0.',
   'operator_mixing':{'OG_R':'(1-beta_0*a_s/eps)*OG_B+(6*C_F*a_s/eps)*OJ_B+O(a_s^2)',
                      'OJ_R':'(1-4*C_F*a_s+O(a_s^2))*OJ_B; its MS poles start at a_s^2'},
   'mixing_derivation':'epsilon^(alpha beta rho sigma)*gamma_beta*gamma_rho*gamma_alpha=-6*i*gamma^sigma*gamma5; full-d tensor average and complete diagram phase give bare OG pole -(24/d)*C_F*a_s/eps relative to iOJ tree, hence +6*C_F*a_s/eps MS insertion.',
   'anomaly_normalization':'In the massless flavor-singlet AB convention OJ_R=2*T_F*n_f*a_s*OG_R (T_F=1/2 here). Used as a local current convention only, never to infer an endpoint.',
   'reference_conversion':'Larin uses epsilon*G*G=2*OG, so its off-diagonal 12*C_F*a_s/eps becomes 6*C_F*a_s/eps here.',
   'pure_gluon_order_counting':'<gg|OJ|0> has no tree term and starts with one quark loop. Thus one-loop Z_GJ times this hard form factor first affects the gluonic DPS skeleton two relative powers of a_s later, not its one-relative-loop two-total-loop correction. The operator counterterm itself must still be retained for open quark/contact matrix elements.',
   'diagonal_insertions':'For two hard OG insertions: -beta_0*a_s/eps on each hard operator times its lower-order matrix element. For two explicit gs factors: coupling insertion -beta_0*a_s/eps times that lower-order graph. External-field/LSZ and other UV insertions remain explicit.',
   'coupling_in_cA':'If a convention writes c_A=a_s^r*chat_A, reexpress c_A0 using Z_alpha^r; extra factor is -r*beta_0*a_s/eps per c_A. Do not add it when c_A is already treated as an independent renormalized coefficient.',
   'scalar_comparison':'HG^2 has the derivative/source vertices tied to its one diagonal operator coefficient and gs; no parity-odd OJ mixing. Equality of leading diagonal UV poles does not equate scalar and pseudoscalar finite endpoint tensors.',
   'scalar_local_action_derivative':'At fixed rescaled gauge connection g_s*A, the gauge-kinetic source has Z_HH=1+a_s*d(log Z_alpha)/d a_s modulo separately retained BRST/EOM contacts. If Z_alpha=1-beta0*a_s/eps+a_s^2[beta0^2/eps^2-beta1/(2eps)], then Z_HH=1-beta0*a_s/eps+a_s^2[beta0^2/eps^2-beta1/eps]. This is a local action-derivative identity; no scalar endpoint is imported or recalculated.',
   'uncomputed':['Axial endpoint numerator integration','Evanescent operator mixing matrix elements','Singlet double-triangle region/overlap integrals','Complete pseudoscalar EFT/field/coupling counterterm matrix elements','Full finite renormalized difference'],
   'new_G_chart_preparation':'axial_glauber_tensor.json derives Delta_AA-VV=-2*(khat.mhat)*H and integrates its T11 and S111 hatted transverse masters at symbolic D before epsilon expansion. Longitudinal coefficients, finite-delta comparison and full overlaps remain missing.',
   'status':'FORMAL/LOCAL ONLY; vector endpoint completion and every required overlap remain prerequisites for an axial endpoint claim.'}
}

families=[
 ('Q6','quark','Six one-orientation same-fermion-loop Q.23 graphs','Ordered words/denominators supplied; local normalization defined','M_Q6[R,F]'),
 ('Qrev','quark','Reverse fermion-loop orientations','Formal C and color parity derived; full integrated partners not evaluated','M_Qrev[R,F]'),
 ('Qbeam','quark','Beam reflections and hard-current attachments','Required routing/attachment closure','M_Qbeam[R,F]'),
 ('Qcontact','quark','Inverse-fermion/parent Ward descendants, repeated propagators, finite-delta terms','Keep D-i*delta and original repeated pole','M_Qcontact[R,F]'),
 ('Qchi','quark','chi Wilson emissions, collinear seagulls and two-parton operator contacts','Operator definitions fixed; matrix elements missing','M_Qchi[R,F]'),
 ('Qhard1','quark','One-loop hard qq-current on each hard insertion','Local Z5 fixed; complete open hard matrix element separate','M_Qhard1[R,F]'),
 ('Qsing','quark','AA two separate singlet AVV triangles linked by a gluon','Required if axial flavor traces nonzero; outside Q6','M_Qsing[R,F]'),
 ('A16','pseudoscalar','Three cubic source channels plus source quartic, hard three exchanges plus contact','Supplied covariant source/current; endpoint integration incomplete','M_A16[R,F]'),
 ('AW','pseudoscalar','B linear/quadratic Wilson and pair-12 reducible terms','Complete quadratic rule defined; J-J12-JW is only collinear subset','M_AW[R,F]'),
 ('Abeam','pseudoscalar','Beam reflections and other hard/source attachment partners','Required graph mapping','M_Abeam[R,F]'),
 ('Act','pseudoscalar','Diagonal OG and coupling/field counterterms','Local coefficients defined; lower-order matrix elements must be inserted','M_Act[R,F]'),
 ('AGJ','pseudoscalar','OG->OJ mixing counterterm','Local +6*CF*a_s/eps derived; pure gg tree matrix element zero by field content; quark/contact insertions retained','M_AGJ[R,F]'),
 ('QCDloops','both','Self energies, ghosts, matter loops, coupling and external-state renormalization','Required gauge/UV graph closure','M_QCDloops[R,F]'),
 ('Soft','both','Incoming soft Wilson network','Definitions fixed; actual loop matrix elements missing','M_S[R,F]'),
 ('Glauber','both','Tree-normalized Glauber potential and its soft/background completion','Zero-soft normalization derived; loop matrix elements missing','M_G[R,F]'),
 ('Ultrasoft','both','Ultrasoft boundaries, if the original pinch graph requires them','Must establish graph-specific support','M_U[R,F]'),
 ('Forests','both','Every ordered nested/disjoint S,G,U and collinear overlap forest','Ordering fixed; actual overlap integrals missing','M_overlap[R,F]'),
 ('Infinity','both','Longitudinal infinity, Abel and transverse contact distributions','Distributional prescription fixed; cancellation not inferred','M_infinity[R,F]'),
 ('Evanescent','both','Physical/evanescent operator mixing','Keep complete d-dimensional basis; Z and M not evaluated','Z_PE*M_E + Z_EP*M_P'),
]
closure=[]
for key,channel,description,status,missing in families:
    closure.append({'id':key,'channel':channel,'graph_family':description,'status':status,
                    'matrix_element_symbol':missing,'matrix_element_value':None,
                    'null_means':'Unevaluated, never zero','endpoint_coefficient_assigned':False})

(HERE/'convention_record.json').write_text(json.dumps(record,indent=2)+'\n')
(HERE/'graph_closure_subtractions.json').write_text(json.dumps({'record_id':record['record_id'],
    'all_missing_values_explicit':True,'families':closure,
    'ordered_single_collinear_forest':record['ordered_regions']['expanded_single_collinear_forest'],
    'closure_verdict':'NOT ESTABLISHED: no channel-complete graph/overlap matrix-element sum has been evaluated.'},indent=2)+'\n')

axial_status={
 'record_id':record['record_id'],
 'completed':['Result-independent BMHV/operator conventions','New symbolic-d local Z5 derivation','New local OG->OJ UV mixing numerator and counterterm','New evanescent AVV triangle derivation of the local anomaly sign','Formal C/reverse-orientation structure with exact color checks','Actual leading-Glauber AA-minus-VV numerator and integrated hatted T11/S111 masters before epsilon expansion','Perturbative-order and graph-family inventory'],
 'not_completed':record['axial_and_pseudoscalar']['uncomputed'],
 'axial_endpoint_amplitude_claimed':False,
 'endpoint_matching_tensors':{'delta_R2':None,'delta_R1':None,'delta_R0':None},
 'null_means':'Uncomputed, not zero',
 'joint_scalar_conventions':'Awaiting scalar record',
}
(HERE/'axial_status.json').write_text(json.dumps(axial_status,indent=2)+'\n')
print('Wrote convention_record.json, graph_closure_subtractions.json and axial_status.json.')
print('No endpoint coefficient has been assigned. Scalar joint validation remains awaiting input.')
