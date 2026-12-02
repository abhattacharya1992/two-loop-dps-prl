#!/usr/bin/env python3
"""New local BMHV Clifford algebra, UV insertion and orientation checks.

No project coefficient, scalar-channel expression or old calculation is loaded.
This script reads no external files.  The dimension h=d-4 is symbolic.  A single
representative hat axis parallel to Lhat and a distinct perpendicular hat axis
implement the sum over h axes, with multiplicities 1 and h-1 respectively.
Only local UV poles are integrated; no DPS endpoint is inferred.
"""
from pathlib import Path
from itertools import permutations
import json
import sympy as s
from sympy.physics.matrices import mgamma

HERE = Path(__file__).resolve().parent
I = s.I
h, d, eps = s.symbols('h d eps')
a_s, CF, nf, beta0 = s.symbols('a_s C_F n_f beta_0')
L = s.symbols('L0:4')
lh = s.symbols('Lhat')


def blade_product(a, b):
    """Clifford product of orthogonal basis blades in (+-----) signature."""
    work = list(a)
    factor = s.S.One
    for axis in b:
        factor *= (-1) ** sum(j > axis for j in work)
        if axis in work:
            factor *= 1 if axis == 0 else -1
            work.remove(axis)
        else:
            work.append(axis)
            work.sort()
    return factor, tuple(work)


def add(*items):
    out = {}
    for item in items:
        for blade, coefficient in item.items():
            out[blade] = s.expand(out.get(blade, 0) + coefficient)
    return {blade: s.factor(c) for blade, c in out.items() if c != 0}


def scale(k, a):
    return {blade: s.expand(k * c) for blade, c in a.items() if k * c != 0}


def mul(*items):
    out = {(): s.S.One}
    for item in items:
        nxt = {}
        for b1, c1 in out.items():
            for b2, c2 in item.items():
                factor, blade = blade_product(b1, b2)
                nxt[blade] = nxt.get(blade, 0) + factor * c1 * c2
        out = {blade: s.expand(c) for blade, c in nxt.items() if s.expand(c) != 0}
    return out


def gamma(axis, lower=False):
    return {(axis,): s.Integer(-1 if lower and axis else 1)}


g5 = {(0, 1, 2, 3): I}
unit = {(): s.S.One}
assert mul(g5, g5) == unit


def contract_with_full_index(word, has_hat_axis=False):
    terms = [mul(gamma(j, lower=True), word, gamma(j)) for j in range(4)]
    if has_hat_axis:
        terms += [mul(gamma(4, lower=True), word, gamma(4)),
                  scale(h - 1, mul(gamma(5, lower=True), word, gamma(5)))]
    else:
        terms += [scale(h, mul(gamma(5, lower=True), word, gamma(5)))]
    return add(*terms)


def simplify(a):
    return {b: s.factor(v) for b, v in a.items() if s.simplify(v) != 0}


def equal(a, b):
    return simplify(add(a, scale(-1, b))) == {}


def even_hat(a):
    return {b: s.expand((v + v.subs(lh, -lh)) / 2) for b, v in a.items()
            if s.expand((v + v.subs(lh, -lh)) / 2) != 0}


def ratio(a, b):
    ratios = [s.factor(a.get(blade, 0) / c) for blade, c in b.items()]
    assert ratios and all(s.simplify(v - ratios[0]) == 0 for v in ratios)
    assert set(a) == set(b)
    return ratios[0]


slash_bar = add(*[scale(L[j] * (1 if j == 0 else -1), gamma(j)) for j in range(4)])
slash_hat = scale(-lh, gamma(4))
slash_L = add(slash_bar, slash_hat)
hat_L_squared = -lh ** 2

checks = {}
even_differences = {}
for mu in range(4):
    vertex_V = gamma(mu)
    vertex_A = mul(gamma(mu), g5)
    cv = ratio(contract_with_full_index(vertex_V), vertex_V)
    ca = ratio(contract_with_full_index(vertex_A), vertex_A)
    assert cv == -h - 2
    assert ca == 2 - h
    Na = contract_with_full_index(mul(slash_L, vertex_A, slash_L), has_hat_axis=True)
    Nv5 = mul(contract_with_full_index(mul(slash_L, vertex_V, slash_L), has_hat_axis=True), g5)
    diff = even_hat(add(Na, scale(-1, Nv5)))
    expected = mul(add(scale(2 * h, mul(slash_bar, vertex_V, slash_bar)),
                       scale(-4 * hat_L_squared, vertex_V)), g5)
    assert equal(diff, expected)
    even_differences[str(mu)] = {str(blade): str(s.factor(c)) for blade, c in diff.items()}
    # The longitudinal-gauge UV numerator has two adjacent slash products.
    longitudinal_A = mul(slash_L, slash_L, vertex_A, slash_L, slash_L)
    longitudinal_V5 = mul(slash_L, slash_L, vertex_V, slash_L, slash_L, g5)
    assert equal(longitudinal_A, longitudinal_V5)

checks['symbolic_h_clifford_even_hat_identity_all_physical_mu'] = True
checks['longitudinal_gauge_UV_difference_zero'] = True
cv = s.expand(cv.subs(h, d - 4))
ca = s.expand(ca.subs(h, d - 4))
UV_difference = s.factor((ca ** 2 - cv ** 2) / d)
assert s.simplify(UV_difference + 8 * (d - 4) / d) == 0
logmu = s.symbols('L_mu')
bubble = s.exp(s.EulerGamma * eps + logmu * eps) * s.gamma(eps) * s.gamma(1 - eps) ** 2 / s.gamma(2 - 2 * eps)
finite_difference = s.limit(UV_difference.subs(d, 4 - 2 * eps) * bubble, eps, 0)
assert finite_difference == 4
checks['local_Z5_from_symbolic_d_algebra_and_UV_pole'] = True


def permutation_sign(values):
    return (-1) ** sum(values[i] > values[j] for i in range(len(values)) for j in range(i + 1, len(values)))


# OG = (1/2) epsilon G G, source +i OG -> two-gluon rule +4i epsilon k1 k2.
# The open-quark UV graph has phase -4 and propagator numerator /k.
# Tensor reduction produces epsilon^{abrs} gamma_b gamma_r gamma_a / d.
mixing_identities = {}
for sigma in range(4):
    acc = {}
    for alpha, beta, rho in permutations([j for j in range(4) if j != sigma]):
        sign = permutation_sign((alpha, beta, rho, sigma))
        acc = add(acc, scale(sign, mul(gamma(beta, lower=True), gamma(rho, lower=True), gamma(alpha, lower=True))))
    expected = scale(-6 * I, mul(gamma(sigma), g5))
    assert equal(acc, expected)
    mixing_identities[str(sigma)] = '-6*i*gamma(sigma)*gamma5'
OG_bare_UV_coefficient = s.simplify((-4) * I * (-6 * I) / d)
assert OG_bare_UV_coefficient == -24 / d
OG_to_OJ_MS = -s.limit(OG_bare_UV_coefficient, d, 4) * CF * a_s / eps
assert OG_to_OJ_MS == 6 * CF * a_s / eps
checks['OG_to_OJ_local_UV_clifford_and_phase'] = True

# Explicit four-dimensional trace-sign audit in the same symbolic algebra.
for axes in permutations(range(4)):
    trace_value = 4 * mul(g5, *[gamma(j) for j in axes]).get((), 0)
    assert s.simplify(trace_value + 4*I*permutation_sign(axes)) == 0
checks['trace_gamma5_four_barred_gammas_minus4i_epsilon_upper'] = True

# Local singlet anomaly: derive the evanescent divergence of an AVV triangle.
# All external vectors are barred.  The two inverse-propagator terms in the
# axial Ward identity are the vector-Ward-preserving shifted bubble contacts;
# the remaining insertion is -2 slash(Lhat) gamma5.  For each antisymmetric
# external tensor component choose the two complementary momentum axes.  The
# complete trace is polynomial in unrestricted Lbar and independent of it.
mom_a, mom_b, TF = s.symbols('k1_component k2_component T_F')
anomaly_trace_checks = {}
for mu in range(4):
    for nu in range(mu+1, 4):
        ra, rb = [j for j in range(4) if j not in [mu,nu]]
        ka = scale(mom_a*(1 if ra==0 else -1), gamma(ra))
        kb = scale(mom_b*(1 if rb==0 else -1), gamma(rb))
        q = add(ka,kb)
        ward_rhs = add(mul(add(slash_L,q),g5),mul(g5,slash_L),scale(-2,mul(slash_hat,g5)))
        assert equal(mul(q,g5),ward_rhs)
        trace_word = mul(slash_hat,g5,slash_L,gamma(nu),add(slash_L,kb),gamma(mu),add(slash_L,q))
        ev_trace = s.expand(-8*trace_word.get((),0)) # -2 Ward insertion times Tr 1=4
        E = permutation_sign((mu,nu,ra,rb))*(1 if ra==0 else -1)*(1 if rb==0 else -1)*mom_a*mom_b
        assert s.simplify(ev_trace-(-8*I*E*hat_L_squared)) == 0
        anomaly_trace_checks[f'{mu},{nu}']='-8*i*E(mu,nu;k1,k2)*Lhat^2'

# Feynman parameter 2! times the triangle-simplex volume 1/2 is one for this
# constant numerator.  The UV integral is i/(16pi^2 eps) times h/d.
# Diagram phase: (i OJ vertex=slash(q) gamma5)*(ig)^2*i^3*(-1)=-i*g^2.
# Divide the result, with two loop orientations, by i OG_tree=4i E.
anomaly_ratio = s.simplify(s.limit(2*TF*(-I)*(-8*I)*I*((d-4)/(d*eps)).subs(d,4-2*eps)/(4*I),eps,0)*a_s*nf)
assert anomaly_ratio == 2*TF*a_s*nf
checks['local_AVV_anomaly_from_evanescent_triangle_UV_pole'] = True

# Matrix checks are auxiliary checks of the C anti-automorphism, not d interpolation.
g4 = [mgamma(j) for j in range(4)]
g54 = I * g4[0] * g4[1] * g4[2] * g4[3]
C4 = I * g4[2] * g4[0]
sigma1 = s.Matrix([[0, 1], [1, 0]])
sigma2 = s.Matrix([[0, -I], [I, 0]])
g6 = [s.kronecker_product(g, s.eye(2)) for g in g4]
g6 += [I * s.kronecker_product(g54, sigma1), I * s.kronecker_product(g54, sigma2)]
C6 = s.kronecker_product(C4, sigma2)
g56 = s.kronecker_product(g54, s.eye(2))
for gs, cc, gamma5 in [(g4, C4, g54), (g6, C6, g56)]:
    for gammaj in gs:
        assert cc * gammaj.T * cc.inv() == -gammaj
    assert cc * gamma5.T * cc.inv() == gamma5
    for j in range(4):
        axial = gs[j] * gamma5
        assert cc * axial.T * cc.inv() == axial
checks['C_vector_minus_axial_plus_in_4_and_6_dimensions'] = True

# Fundamental SU(3) traces check reversal with the cubic source f tensor fixed.
zero = s.S.Zero
lambda_matrices = [
    s.Matrix([[0,1,0],[1,0,0],[0,0,0]]),
    s.Matrix([[0,-I,0],[I,0,0],[0,0,0]]),
    s.diag(1,-1,0),
    s.Matrix([[0,0,1],[0,0,0],[1,0,0]]),
    s.Matrix([[0,0,-I],[0,0,0],[I,0,0]]),
    s.Matrix([[0,0,0],[0,0,1],[0,1,0]]),
    s.Matrix([[0,0,0],[0,0,-I],[0,I,0]]),
    s.diag(1,1,-2)/s.sqrt(3),
]
ts = [m / 2 for m in lambda_matrices]
color_checks = []
for a in range(8):
    for b in range(8):
        orig = [zero, zero, zero]
        rev = [zero, zero, zero]
        for tc in ts:
            comm = tc*ts[a] - ts[a]*tc
            orig[0] += s.trace(tc*ts[a]*ts[b]*tc)
            orig[1] += s.trace(ts[a]*tc*ts[b]*tc)
            orig[2] += s.trace(comm*ts[b]*tc)
            rev[0] += s.trace(tc*ts[b]*ts[a]*tc)
            rev[1] += s.trace(tc*ts[b]*tc*ts[a])
            rev[2] += s.trace(tc*ts[b]*comm)
        for j in range(3):
            assert s.simplify(rev[j] - ([1,1,-1][j])*orig[j]) == 0
        if a == b == 0:
            color_checks = [str(s.simplify(v)) for v in orig]
checks['SU3_reversed_source_color_factors_1_1_minus1'] = True

words = {
    'qh': ['p','g_lambda_prime','Q','g_mu','r','Gamma2','r2','g_nu','m','g_lambda','h','Gamma1'],
    'qbarh': ['p','g_mu','Qbar','g_lambda_prime','r','Gamma2','r2','g_nu','m','g_lambda','h','Gamma1'],
    'gh': ['p','g_kappa','r','Gamma2','r2','g_nu','m','g_lambda','h','Gamma1'],
    'qQ': ['p','g_lambda_prime','Q','g_mu','r','Gamma2','r2','g_nu','m','Gamma1','Q','g_lambda'],
    'qbarQ': ['p','g_mu','Qbar','g_lambda_prime','r','Gamma2','r2','g_nu','m','Gamma1','Q','g_lambda'],
    'gQ': ['p','g_kappa','r','Gamma2','r2','g_nu','m','Gamma1','Q','g_lambda'],
}
orientation = {}
for graph, word in words.items():
    n_qcd = 3 if graph.startswith('g') else 4
    color_reversal = -1 if graph.startswith('g') else 1
    rows = {}
    for channel, nA in [('VV',0),('VA',1),('AV',1),('AA',2)]:
        c_vertex = (-1)**(n_qcd + 2 - nA)
        rows[channel] = {'vertex_C_parity':c_vertex, 'color_reversal':color_reversal,
                         'combined_reversal_parity':c_vertex*color_reversal}
        assert c_vertex * color_reversal == (-1)**nA
    orientation[graph] = {'original_order':word, 'reverse_order':list(reversed(word)),
                          'channels':rows, 'restriction':'Reverse physical fermion momentum arrows and color order; keep original gluon routing/regulators and transpose each current locally. Do not commute Gamma1 through Gamma2.'}

out = {
    'scope':'LOCAL UV and formal orientation algebra only; no axial DPS endpoint has been calculated.',
    'input_files_read':[],
    'checks':checks,
    'formal_dimensions':{'physical':4,'evanescent':'h=d-4','d':'4-2*eps'},
    'clifford_contraction':{'vector':str(cv),'axial':str(ca),
                            'UV_average_difference':str(UV_difference)},
    'even_hat_difference':'[2*(d-4)*slash(Lbar)*gamma(mu)*slash(Lbar)-4*Lhat^2*gamma(mu)]*gamma5',
    'even_hat_component_polynomials':even_differences,
    'off_shell_UV_bubble':str(bubble),
    'finite_axial_minus_vector_gamma5':str(finite_difference*CF*a_s),
    'Z5_one_loop':str(1-4*CF*a_s),
    'finite_insertions_on_one_loop_gg_to_two_currents':{'VV':'0','VA':'-4*C_F*a_s*A_VA^(1)','AV':'-4*C_F*a_s*A_AV^(1)','AA':'-8*C_F*a_s*A_AA^(1)'},
    'OG_definition':'G_mu_nu^a*Gtilde^{a mu nu} = (1/2)*epsilon^{mu nu rho sigma} G^a_mu_nu G^a_rho_sigma; no alpha_s in operator',
    'OJ_definition':'partial_mu sum_f(bar(q_f)*bar(gamma)^mu*gamma5*q_f)',
    'OG_source_two_gluon_rule':'+4*i*delta_ab*epsilon^{alpha beta rho sigma} k1_rho k2_sigma',
    'OG_UV_epsilon_clifford':mixing_identities,
    'OG_bare_one_loop_UV_relative_to_iOJ_tree':str(OG_bare_UV_coefficient*CF*a_s/eps),
    'OG_to_OJ_minimal_counterterm':str(OG_to_OJ_MS),
    'trace_gamma5_four_barred_gammas':'-4*i*epsilon^(mu nu rho sigma)',
    'local_AVV_triangle_evanescent_trace':anomaly_trace_checks,
    'local_anomaly_OJ_over_OG':str(anomaly_ratio),
    'local_anomaly_scope':'Derived with off-shell external momenta and vector-Ward-preserving dimensional shifts. This fixes a local operator normalization; no double-triangle or DPS endpoint integral is evaluated.',
    'renormalized_operator_direction':'O_R=Z*O_B',
    'SU3_color_original_diagonal':[str(v) for v in color_checks],
    'orientation':orientation,
    'singlet_scope':{
        'single_fermion_loop':'Both hard currents on same massless quark loop: retain original ordered BMHV words; complete orientation pair has VV/AA even and VA/AV odd.',
        'double_triangle':'Two separate AVV triangles linked by one gluon are an additional order-g_s^4 two-loop AA family. Their flavor factor is (sum_f a_1f)*(sum_f a_2f); VV/VA vanish by C at the vector triangle. Not contained in six same-loop words.',
        'nonsinglet_condition':'For complete massless degenerate flavor multiplets with zero axial flavor trace, each singlet triangle cancels after the flavor sum. This is conditional, not assumed here.',
        'current_MS_pole':'Singlet/nonsinglet current MS poles start at a_s^2; on a one-loop gg-current amplitude they first contribute at three total loops. The order-a_s finite Z5 insertion is required at two total loops.',
        'uncomputed':'The two-loop double-triangle matrix elements, their endpoint/overlap forests, and all axial evanescent matrix elements remain uncomputed.'
    },
    'endpoint_inference':'NONE',
}
(HERE/'formal_axial_results.json').write_text(json.dumps(out, indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k not in ['even_hat_component_polynomials','orientation']}, indent=2))
print('PASS: new symbolic-h Clifford identity, d-dependent UV factor, OG mixing numerator, and orientation checks.')
