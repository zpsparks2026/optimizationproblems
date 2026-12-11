# Weighted five-frame orthant exclusion, including near-antipodal anchors
Zach Sparks — falsIF.ai, 11 December 2026. GPT-6.2 assisted derivation and local exact arithmetic. Previous GPT/Claude signed-geometry work is acknowledged. This is a scoped sufficient exclusion, not an unrestricted kissing-number improvement, a catalogue entry, a priority claim, or a peer-reviewed paper.

## Theorem
Let C be a spherical code in R^5 (unit vectors, distinct inner products <=1/2) containing ten distinct anchor points p_i,q_i, i=1,...,5. Put d_i=(p_i-q_i)/2 and m_i=(p_i+q_i)/2. Choose nonnegative real numbers h_i >= 1/2+||m_i||, positive weights w_i, and lambda>0 such that S=sum_i w_i d_i d_i^T >= lambda I (Loewner order). If
    sum_i w_i h_i^2 < 3 lambda/2,
then |C|<=42. No exact antipodal, orthonormal, or sign-symmetry assumption is needed. This criterion is valid also for arbitrary rank-five linear measurements with the asserted two-sided caps; the pair hypotheses supply those caps.

## Proof
For x outside the ten anchors, p_i dot x and q_i dot x are <=1/2. Adding/subtracting the midpoint gives |d_i dot x| <= 1/2 - m_i dot x <= h_i. Assign each such x to one of the 32 sign patterns of (d_1 dot x,...,d_5 dot x), assigning zero to the positive sign. For two residuals x,y with the same sign pattern, set a_i=|d_i dot x|, b_i=|d_i dot y|. Both are in [0,h_i]. Since a_i^2<=h_i a_i, b_i^2<=h_i b_i and (h_i-a_i)(h_i-b_i)>=0,
    a_i^2+b_i^2-a_i b_i <= h_i^2.
Rearranging gives (a_i-b_i)^2<=2h_i^2-a_i^2-b_i^2. The left side is (d_i dot (x-y))^2 because the signs agree (including the zero convention). Sum with positive weights:
    lambda ||x-y||^2 <= (x-y)^T S (x-y)
       <= 2 sum_i w_i h_i^2 - x^T S x - y^T S y
       <= 2 sum_i w_i h_i^2 - 2 lambda < lambda.
Thus ||x-y||^2<1, i.e. x dot y>1/2, impossible for distinct code points. Each orthant contains at most one residual. There are 32 orthants and 10 anchors. This is a universal proof, not an inference from finite grid tests.

## Exact robust corollary
Suppose ||m_i||<=1/30 and |d_i dot d_j|<=1/100 for i!=j. Since p_i,q_i are unit, d_i dot m_i=0 and ||d_i||^2=1-||m_i||^2. Let D have columns d_i. The diagonal of D^T D is at least 899/900 and its off-diagonal entries have absolute value <=1/100. For any v, the elementary inequality 2|v_i v_j|<=v_i^2+v_j^2 gives v^T D^T D v >=(899/900-4/100)||v||^2=(863/900)||v||^2. Hence D is invertible and DD^T has the same eigenvalues as D^T D, so S=DD^T >=(863/900)I. Take all w_i=1, h_i=8/15, lambda=863/900. The exact strict gap is 3 lambda/2 - 5 h_i^2=29/1800. Two residuals in one orthant would have squared distance <=834/863 and dot >=446/863>1/2. In particular five mutually orthogonal exact antipodal pairs are included. The uniform near-pair condition implies p_i dot q_i <= -449/450 (since p_i dot q_i=2||m_i||^2-1). This is a sufficient condition, not an assertion that all 43-point codes must contain such anchors.

## Exact nonuniform certificate and negative controls
To establish a nonempty domain outside the exact-pair hypothesis, let e_i be the coordinate axes (cyclic indices). Use t_1=19/200 and t_2=...=t_5=1/2000, c_i=(1-t_i^2)/(1+t_i^2), s_i=2t_i/(1+t_i^2). Set p_i=c_i e_i+s_i e_(i+1) and q_i=-c_i e_i+s_i e_(i+1). All ten points are distinct unit vectors; the accompanying exact verifier checks all 45 pairwise inequalities and confirms no pair has dot -1. Here d_i=c_i e_i, m_i=s_i e_(i+1). With h_i=1/2+s_i and w_i=1/c_i^2, S=I and lambda=1. The exact gap is
    53874589928216325769/11173330029332890333476 > 0.
For uniform weights the largest possible lambda is min_i c_i^2, and the gap is
    -3226470441587644108079/104256712672336788041284 < 0.
Thus the weighted test accepts this anchor configuration while the unweighted version cannot; this is not a 43-point witness or a claim of separation from every earlier geometric exclusion. The strict inequality cannot simply be changed to non-strict: in the abstract cap criterion take S=I, h=(1/2,1/2,1/2,1/2,sqrt(1/2)), x=(1/2,1/2,0,0,sqrt(1/2)), y=(0,0,1/2,1/2,sqrt(1/2)). Both are unit vectors in the same sign cell, with dot=1/2 and sum h_i^2=3/2. This example is a boundary control for the cap argument, not an anchor code.

## Replay and scope
Run python five_frame_replay.py (stdlib only). Observed exact local replay: 45 pair checks, 31 principal-minor checks, 10,201 rational scalar grid controls, three rejected invalid certificate controls. Repeated output was byte-identical. The universal proof above, not grid sampling, supplies the transfer to every continuous code. Verifier SHA256 4195f6fbb2fd89818be9f2cfdd531471165c62c07e62260a0d3dfe57eb8a5c1c; observed.json SHA256 f64d6a9f16115e4cac11b6821d79d7e370694fe7bcd434ad1919e4bab919a6a5. No third-party certificate data redistributed.

Comparators checked 2026-12-11: Tao #29 https://teorth.github.io/optimizationproblems/constants/29a.html still displays 40–44; Tomar's preprint https://www.mefyi.com/papers/kissing-numbers-five-seven/ first posted 27 Oct 2026 reports exact rational <=43 (not independently replayed here). Nyam-Osor's November 20 preprint https://zenodo.org/records/24383942 reports a fully formalized exclusion of 43-point codes with six exact antipodal pairs; indexed abstract https://aixiv.online/abs/2611.02115 explicitly does not exclude five pairs. This note has different hypotheses (five disjoint pairs with quantitative frame conditions, potentially none exactly antipodal). No dominance of the complete prior result, novelty, or unrestricted <=42 is asserted. Limited same-scope literature/Feng search did not establish priority; further comparison is needed before a priority claim. Earlier signed 18-pair residual note is a different scope. Exact geometric proof and local verification are distinct from actual native validation: existing S192 qualification is not a claim-specific receipt; no new native execution, full kernel certification, independent external review, or Governor release occurred. Human-authorized scoped note under v1.3.
