# Homogeneous soft reduction and transverse overlap bounds

## Quark channel: homogeneous soft expansion in symbolic d

Use light-cone vectors p,n with p.n=1 (s=2 in these units), four physical basis vectors p,n,e1,e2, and two independent evanescent transverse vectors Khat,Lhat with symbolic Gram entries kk,kl,ll. The ordinary soft scaling has K^-=O(lambda^2), the p2-jet plus residual O(lambda^2), transverse components O(lambda), and l^+,l^-,l_T=O(lambda). Use the exact graph routing of the earlier scalar audit, keeping x,y and the O(lambda^2) external longitudinal variations symbolic. In the oriented crossed box the gamma string at tree level is

    E1 /k Gamma1 (-/r) E2 /rb Gamma2 (-/kb).

Here E1,E2 are transverse incoming gluon polarizations, Gamma1,Gamma2 are arbitrary vector currents in the four-dimensional physical subspace. For a forward quark segment, insertion of a soft gluon creates /k_up gamma^rho /k_down; on a reversed segment the oriented momenta are negative and occur in reverse order. The exact identity

    /k gamma^rho (/k+/l) = 2 k^rho /k - k^2 gamma^rho + /k gamma^rho /l

motivates but does not by itself establish the eikonal reduction. The eikonal replacement in the graph removes the downstream numerator and replaces its propagator by 1/(2 k_up.l+i0); the numerator multiplying the upstream /k is 2 times the **oriented** k_up. For a parent attachment retain the full three-gluon numerator. No eikonal substitution is made at that source.

To evaluate the trace in general dimension without using a finite-dimensional d-dimensional matrix representation, use an exterior-grade Clifford basis. For a blade X_j of grade j,

    gamma^mu X_j gamma_mu = (-1)^j (d-2j) X_j.

The scalar part of the product of two grade-j blades is (-1)^{j(j-1)/2} times the determinant of their Gram matrix; the trace is four times that scalar part. Multiplication of a vector into a blade is its wedge plus interior product. These identities are algebraic for a formal metric and retain the evanescent Gram entries. No gamma5 trace is calculated. The program rejects superleading numerator powers rather than silently dropping them. It expands the actual propagator virtualities at the selected scaling and checks their leading coefficients.

For each hard subsystem there are two sources on the other hard subsystem and two parent sources with two distinct routings each, and two daughter attachments. This gives 24 ordered source/attachment/routing cases. Test the four pairs of incoming transverse polarizations and the 16 pairs of basis components of the outgoing vector currents. The latter cover the complete physical vector subspace by multilinearity; they need not individually be physical on-shell Z polarizations. Results: 1536/1536 comparisons; 64 nonzero full LP numerators, all identical termwise to their eikonal replacements including the full list of leading denominators; 64 opposite-eikonal-sign controls. The other comparisons have zero LP contribution on both sides. Relative colour weights do not enter a termwise equality. Reversing fermion flow for vector currents preserves the equality by the transposition/charge-conjugation identity of the Clifford trace. It does not prove a prescription for axial gamma5 in d dimensions.

Eight independent explicit four-dimensional gamma-matrix trace controls and one evanescent symbolic trace control passed. See `quark_soft.json`, `quark_soft.log`, `quark_clifford.log`. The scope is the homogeneous cross-subsystem soft attachment system and the parent routings, not every topology, the within-subsystem hard matching, self-energy regions, axial-current scheme conversion or the full two-loop integration. Both the full graph and the eikonal replacement are separately expanded in lambda. The generic leading coefficients are compared, not subleading terms near exceptional endpoints.

## Causal reduction for the HH/AA attachment systems

The earlier `verify_causal_groups.py` returned 88/96 direct signed-denominator groups per model. For the remaining eight per model, it attempted exact numerator division before adding the full and eikonal numerators at their identical denominators. This was an unnecessarily weak grouping algorithm, not evidence for a nonzero boundary distribution.

In the improved algorithm, first retain the sign of every leading virtuality multiplying the Feynman prescription. Factors x,1-x,y,1-y are nonsingular with fixed signs for the interior domain. Combine the complete numerator over identical multisets of signed singular factors and a common smooth denominator. Only then cancel a polynomial factor against its own signed propagator. Finally add the resulting signed groups. The script never equates 1/(u+i0) and 1/(u-i0). All 96 cases per model pass; the 16 former diagnostic cases vanish. For example, for a source on kb and attachment to r in HH, with the two incoming linear polarizations equal to e1, the difference of full and eikonal numerators is

    -24 x y (x^2-1) (y-1)(y-2) lp lm

in the script's reduced SU(2) colour and p.n=1 normalization. The other factors are exactly the same; the two soft eikonal denominators are 2 y lp+i0 and 2(x-1) lm+i0. After multiplying out the lp,lm factors the difference cancels the contact and tip numerators in their common box and soft denominators. This mechanism is different from equating opposite causal poles.

### Distributional meaning on regular transverse charts

For nonzero LP terms with the source and sink on opposite hard subsystems, the four near-shell virtualities are (after division by lambda^2)

    2 x B-K^2,  -2(1-x)B-K^2,
    2 y (dx-A)-W^2, -2(1-y)(dx-A)-W^2,

where K,W denote the respective Euclidean transverse vectors in the two jets (W may contain L), and A,B are the longitudinal residuals. The poles in each pair are separated by K^2/[2x(1-x)] or W^2/[2y(1-y)]. At fixed nonzero K,W, two opposite causal poles of the same beam cannot coincide. All other singular denominators in the nonzero ordinary-soft terms are the soft gluon virtuality 2 lp lm-L^2 and factors proportional to lp or lm. For L^2>0 the soft-gluon pole cannot intersect either longitudinal zero. The two longitudinal zero surfaces themselves are independent coordinates. Thus on a compact test-function chart separated from K=0,W=0,L=0 and x,y endpoints, the relevant boundary-value products exist: partial fractions in A and B separate their distinct poles; lp and lm have a tensor-product boundary value and the soft pole is smooth there; on the soft pole lp,lm are nonzero. A repeated factor of the same prescription is interpreted by the usual derivatives of the one-variable boundary value. Multiplication by u satisfies u/(u+i0 sign)=1 as a distribution. Consequently the signed grouping reduction is valid on these charts. This argument does not rely on the bare expansion of a finite i0 into different lambda powers or on choosing opposite prescriptions equal.

A rapidity-regulator weight singular on lp-lm=0 requires a defined product/analytic prescription. On compact charts one may establish equality first with a common smooth regulator or smooth tests (including away from that diagonal), then continue a specified common analytic regulator wherever that continuation exists. This does not prove that the extension at excluded transverse strata is the physical overlap subtraction. A distribution supported on those strata is invisible to the punctured-chart proof. The next subsection addresses two projected overlap estimates, not all such distributions.

## Joint transverse bound for the projected, phase-subtracted cross-pair

The exact longitudinal scalar exchange with two positive offsets u,v has, in units of 2 pi i,

    I(A,u,v)=[ln(A/(uv))-i pi]/(A+uv), A=|l_T|^2.

Set l_T=lambda L, k_T=lambda K, q_T=lambda Q with nonzero Q fixed. Write u=lambda^2 U(K,L), v=lambda^2 V(K,L), w=lambda^2 U V, a=|L|^2. The scaled difference from the leading fixed-L approximation is

    E_lambda(a,w) = -w [ln(a/w)-i pi]/[a(a+w)].

Assume compact support in the scaled transverse variables, fixed fractions bounded away from the endpoints, and 0<=UV<=M. No positive lower bound on U or V is assumed; at w=0 the difference is defined by its limiting value for a>0. For the projected cross-pair current, each tree splitting numerator is linear in its relative transverse momentum. Therefore its absolute splitting weight is bounded by C/(|K||K+L-Q|). This includes the physical two collinear splitting singularities, unlike a calculation at fixed generic K. Other smooth bounded factors can be absorbed into C. Retain the phase subtraction S(L)=1-cos(Bhat.L) with fixed scaled Bhat. (A linear phase difference gives a weaker but still positive power bound.)

Let r=|L|, rho=lambda sqrt(M), r0=min(|Q|/2,R_L)>0. For r>=rho, z=a/w>=1, and (ln z+pi)/(1+z) is decreasing in z: its derivative has numerator 1+1/z-ln z-pi<0. Hence

    |E_lambda| <= rho^2/r^4 [ln(r^2/rho^2)+pi].

For r<rho, the same expression with z>=1 is bounded by a constant/r^2; for z<1 use |ln z|<=ln(rho^2/r^2). Together with |S|<=|Bhat|^2 r^2/2, integration over r<rho gives O(rho^2); the annulus rho<r<r0 gives O(rho^2 ln^2(1/rho)).

The K integral of the splitting weight is uniformly bounded for r<r0. Indeed |Q-L|>=|Q|/2, and

    1/(|K||K+L-Q|) <= 2/|Q-L| [1/|K|+1/|K+L-Q|].

The right side is locally integrable in two dimensions on bounded support. For r>=r0, use the preceding large-r bound and the finite joint integral of the splitting weight: at fixed K, integrating 1/|K+L-Q| over bounded L gives a uniform finite constant; then integrate 1/|K|. In particular the possible coincidence K=0 and K+L-Q=0 at L=Q is included in this bound and requires no exclusion. Thus

    integral d^2K d^2L |S(L) E_lambda|/(|K||K+L-Q|)
         = O(lambda^2 ln^2(1/lambda)).

This is an integrated leading-power error estimate for the projected scalar longitudinal factor with its two actual tree splitting weights, including joint transverse endpoints, at fixed nonzero Q and compact scaled support. The bound is for the *subtracted* term. Without S(L), the estimate at r=O(lambda) does not prove suppression. Also it is not an estimate for unbounded transverse integrations or unprojected QCD integrands. The factor S is motivated by the subtracted b-space Wilson-line exchange; the identification of every full-QCD overlap with this factor still requires a derivation. This distinction prevents circular reasoning about ultrasoft cancellation.

## Integrated regulated static parent differences on compact transverse support

The eta-regulated longitudinal static integral in the earlier checkpoint is

    J_eta(u,v)=C_eta (u+v)^(-eta),
    C_eta=-2 pi^2 + 2 i pi^2 tan(pi eta/2).

The parent residue is a difference of eikonal poles with two offsets separated by a positive multiple of the squared relative transverse splitting momentum h^2. Completing the squares in the residue expressions gives the baseline u0=|L|^2/2; each daughter offset is at least |L|^2/2. For a single parent, after the residue difference and its linear splitting numerator the potentially singular weight is bounded by |h|^{-1}|Delta_{c h^2} J_eta(s)|, with s the sum of baseline offsets. For two parents it is bounded by |h j|^{-1}|Delta_{c h^2} Delta_{c' j^2} J_eta(s)|. Here s>=|L|^2, c,c'>0 bounded at interior fractions, and h,j are shifted relative transverse momenta. These expressions refer to the **projected static** sector, not the exact unexpanded diagrams.

For positive real eta and m=1 or 2, the Laplace representation of s^{-eta} and 1-e^{-z}<=z^alpha, 0<alpha<1, give the exact bound

    |Delta_{a1}...Delta_{am} s^{-eta}|
        <= Gamma(eta+m alpha)/Gamma(eta) (a1...am)^alpha s^{-eta-m alpha}.

The gamma ratio is O(eta) at eta->0 for fixed alpha. For a single parent divide by |h|, multiply by the other daughter splitting weight 1/|j| and use s>=L^2. For double parents divide by |h j|. In both cases multiply by the static transverse propagator 1/L^2 and the phase subtraction S(L), which cancels this last power in an absolute bound. Set alpha=1/4, 0<eta<=1/8. The resulting bounds are proportional to eta times

    single: |h|^{-1/2} |j|^{-1} |L|^{-2eta-1/2},
    double: |h|^{-1/2} |j|^{-1/2} |L|^{-2eta-1}.

On compact support these are jointly integrable even when the shifted splitting singularities coincide: the sums of the K-space exponents are <2, so a uniform K bound follows from Holder with conjugate exponents for which each individual power is integrable. The L exponents are <=3/4 or <=5/4, respectively, also <2. Thus these parent differences vanish after joint transverse integration as O(eta), not just at fixed nonzero transverse momenta. This removes a possible nonuniform limit in the stated projected phase-subtracted static model. It is important to retain both parent poles: replacing the finite difference by a single offset destroys the O(eta) factor.

As with the cross-pair error bound, the phase subtraction and compact support are explicit hypotheses; the full QCD renormalised overlap cancellation does not follow. We have not proved that the UV continuation and all omitted unexpanded QCD contributions match this model. See Rothstein and Stewart, arXiv:1601.04695, for the need for consistent Glauber subtractions, and Gardi et al., arXiv:2407.13738, for the possibility of hidden leading regions.


The stated homogeneous reductions and projected bounds do not establish the complete integrated region subtraction.
