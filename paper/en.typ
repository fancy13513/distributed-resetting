#import "style.typ": *
#set document(title:"Sharp bounds and inverse design for optimal rates in distributed resetting")
#show: body=>paper(lang:"en",body)
#sub[STATISTICAL PHYSICS     /     FIRST-PASSAGE PROCESSES]
#ttl[Sharp bounds and inverse design for optimal rates in distributed resetting]
*Abstract.* A Brownian searcher starts each attempt at a random distance from an absorbing target and pays a mean waiting time after each failed attempt. We prove that a fixed law on $m$ positive distances admits at most $m-1$ jumps of the optimal Poisson resetting rate as the wait increases. A single inequality counts coexistence and flat minima across all costs. Every prescribed increasing list of $m-1$ positive switching costs is attainable. At zero wait, arbitrary distinct positive rates with prescribed even contact orders summing to $2m$ determine a unique $m$-distance law realizing precisely those global minima. The inverse problem reduces to generalized Gaussian quadrature followed by continuation to unit mass. Interval certificates exhibit two switches for a simple rational law and validate a sixth-order optimum with response exponent $1/5$.
#pic("switches")
#cap[*Figure 1.* The same three launch distances generate two switches. Only the filled endpoints of each dashed segment are optimal at the corresponding tie. The final launch in the fast phase comes almost exclusively from a site drawn with probability $1/400$. At the second switch the most successful launch moves from the middle site to the far site.]

= 1　The optimization problem

For free diffusion on the line the mean first-passage time diverges. Poisson resetting to a fixed site makes it finite and yields a unique optimal rate [1]. Two-site and continuous launch laws can yield coexistence of distinct optimal rates [2–4]. The closing paragraph of Sec. VI of [4] asks how these observations extend to a refractory period. Refractory renewal theory supplies the objective [5,6]. He [7] proved monotonicity, finiteness of the set of coexistence costs for a fixed compact law separated from the target, and a smooth example with exactly one switch. We ask for a sharp count in terms of the number of launch distances and a converse construction. Our control variable is the mean wait at a fixed spatial law.
#pagebreak()
== 1.1　Renewal and geometry

Consider a target at zero, diffusion coefficient $D>0$, and an independent exponential reset clock of rate $r$ running only during diffusion. After failure the searcher waits an independent nonnegative time of mean $C$ before starting again. There is no initial or terminal wait. The initial and subsequent distances are iid copies of $A$, with probabilities $p_i>0$ at $0<a_1<dots<a_m$. Sites at the same absolute distance count once. Let $s=sqrt(r/D)$, $c=D C$, and let $T_c$ be the physical mean search time multiplied by $D$. The success probability on one excursion is the Laplace transform of its free hitting time evaluated at $r$. Solving the backward equation $D u''=r u$ with $u(0)=1$ and $u(infinity)=0$ gives
$ phi=sum_i p_i e^(-a_i s), quad B=1/phi-1, quad T_c=(s^(-2)+c)B. $
Indeed the mean active duration per attempt is $(1-phi)/r$ and the mean number of failures is $B$. Summing the geometric series gives the successful launch probabilities $frac(p_i e^(-a_i s),phi)$. Both ends of the positive half-axis are excluded by $B>=e^(a_1 s)-1$. Analyticity then makes the minimizer set $M_c$ finite.

In the increasing coordinate $x=B(s)$ write $U(x)=frac(x,s(x)^2)$. Minimization amounts to supporting $U$ from below with slope $-c$ [7]. Adding the two optimality inequalities at costs $c_1<c_2$ orders any optimizers as $x_1>=x_2$. Equality is impossible by stationarity. By compactness, at a positive tie the left and right limiting optimizers are the largest and smallest contacts. The corresponding one-sided derivatives of the minimum value are the extreme expected failure counts, by testing each optimizer at the neighboring cost.

= 2　A sharp count across all costs

At $s in M_c$ let $2h_c (s)$ be the order of the first nonconstant Taylor term. This order is even and invariant under the change to $x$.

#boxth[Theorem 1.][For any law on $m$ distinct positive distances,
$ sum_(c>=0) (sum_(s in M_c) h_c (s)-1) <= m-1. $
The sum denotes the supremum of finite subsums. There are at most $m$ local minima at any one cost, and at most $m-1$ switches over all positive costs.]

*Proof.* Put $g=(1-phi)/s^2$, $q=-phi'$, $f=-g'$ and $R=f/q$. Integrating separately for each distance yields
$ g=integral_0^infinity e^(-s t) w(t) dif t, quad w(t)=EE min(t,A). $
Differentiating $U=g/phi$ with respect to $x$ gives $U'=g-phi R$ and $U''=-phi frac(R'(s),x'(s))$. We bound the number of zeros of $R'$ with multiplicities.
#pagebreak()
Write $partial=(dif)/(dif s)$. Apply successively to both $f$ and $q$ the operators $partial+a_i$ twice each in order $i=1,dots,m-1$, and denote the successive functions by $f_j,q_j$, starting at $j=0$. No $q_j$ vanishes. Each completed pair leaves positive coefficients for the remaining exponentials, and the first step of each pair removes the smallest remaining distance and gives all other terms negative coefficients. With $R_j=f_j/q_j$ and $v=q_j/q_(j+1)$,
$ R_(j+1)=R_j+v R'_j, quad R'_(j+1)=v I^(-1) (I R'_j)', quad I'/I=(1+v')/v, $
where $I$ is positive. Rolle's theorem therefore gives $Z(R'_j)<=1+Z(R'_(j+1))$, with $Z$ counting zeros with multiplicity. It suffices to argue on arbitrary finite collections of zeros.

After $n=2m-2$ operations, $q_n$ is proportional to $e^(-a_m s)$, so $R'_n=frac((partial+a_m) f_n,q_n)$. The identity
$ (partial+a_m)^2 f_n=integral_0^infinity e^(-s t)t w(t) product_(i=1)^m (t-a_i)^2 dif t>0 $
gives $Z(R'_n)<=1$ by applying Rolle to $e^(a_m s)(partial+a_m)f_n$. Consequently $Z(U'')<=2m-1$.

Between successive global minima at one cost, the curvature is positive near both ends and negative somewhere inside. This requires two interior zeros. Each minimum itself contributes multiplicity $2h-2$. The resulting sets at different costs are disjoint by strict ordering. Twice the left side of (2) is thus bounded by $2m-1$, giving the claim by parity. The same two interior zeros between successive local minima at one cost give the local bound. #h(1fr)$square$

= 3　The inverse problem
#boxth[Theorem 2.][Fix distinct $s_j>0$ and positive integers $h_j$ with $sum_j h_j=m$. At zero wait exactly one probability law on $m$ positive distances realizes precisely these optima with contact orders $2h_j$. The solution is nonsingular and continues locally to sufficiently small positive waits with the same prescribed contacts.]

Put $lambda=frac(1,min T_c+c)$. Matching derivatives of $phi$ to orders $0,dots,2h_j-1$ at each $s_j$ with those of
$ F_(lambda,c) (s)=frac(lambda (1+c s^2),lambda+s^2)=c lambda+(1-c lambda)lambda/(lambda+s^2) $
is necessary. We first show why this finite interpolation condition is also sufficient, including for the positive costs in the numerical examples.
#pagebreak()
== 3.1　Why the contacts are global

Permit $phi$ to be the transform of a subprobability with mass $P<=1$ on $l<=m$ distinct nonnegative distances. Let $0<=c lambda<1$ with $lambda>0$. Define
$ H=(1-phi)/s^2+c-phi/lambda=(1/s^2+1/lambda)(F_(lambda,c)-phi). $
For a probability law $H=phi (T_c+c-1/lambda)$. Replace $w$ in (3) by $w_P (t)=(1-P)t+sum_i p_i min(t,a_i)$. Matching values rules out unit mass at the origin. Thus
$ product_(i=1)^l (partial+a_i)^2 H
 =integral_0^infinity e^(-s t) w_P (t) product_(i=1)^l (t-a_i)^2 dif t + c product_(i=1)^l a_i^2>0. $
Repeated weighted Rolle bounds $Z(H)$ by $2l$. The imposed contacts force $l=m$, use all zeros with exactly their assigned even multiplicities, and leave $H$ strictly positive elsewhere since it is positive near zero. For $c=0$ a node at zero is also impossible, as then $H(infinity)=-p_0/lambda<0$.

== 3.2　A starting quadrature

For $c=0$ divide the unknown masses and the target by $lambda$. At $lambda=0$ the limiting transform is $1/s^2$, so the starting problem is positive $m$-node quadrature for $integral_0^infinity v(t)t dif t$ exact on
$ V=op("span"){ t^b e^(-s_j t) : 0<=b<2h_j, b in ZZ }. $
We give the argument for this generalized Gaussian quadrature [8,9]. A nonzero element of $V$ has at most $2m-1$ real zeros counted with multiplicities. Multiply by the inverse exponential of one block and differentiate until that polynomial is gone. The other polynomial degrees are unchanged, and induction with Rolle proves the claim. Removing the highest power in a block lowers the bound by one. Consequently evaluation and first derivatives at $m$ distinct interior nodes are independent conditions. The moment map in nodes and positive weights has invertible Jacobian, since the derivative columns merely acquire positive weights. Two rules with at most $m$ nodes agreeing on $V$ coincide by interpolation on the union of their supports, padded to $2m$ points if needed.

Join the moment vector of any such interior rule to that of the integral by a line segment. Solvability is relatively open by the Jacobian argument. For closedness, write $s_*$ for the least exponent parameter and $d$ for its highest polynomial degree. Multiply weights by $rho(t)=(1+t)^d e^(-s_* t) in V$ and divide test functions by $rho$. The transformed masses stay bounded and the test functions extend continuously to $[0,+infinity]$, with value at infinity the leading coefficient of the slowest block.
#pagebreak()
A subsequential limit therefore has at most $m$ nodes. If fewer than $m$ are interior, let $b$ count interior nodes and $e$ count endpoints, so $2b+e<=2m-1$. Impose double zeros of $v$ at the interior nodes, a simple zero at zero if present, and vanishing of the slowest leading coefficient if infinity is present. Pad to $2m-1$ homogeneous conditions with distinct negative zeros. A nonzero solution exists by dimension, and the zero bound, reduced by one if the leading coefficient was removed, makes the finite multiplicities exact. Choose the sign so $v/rho$ is nonnegative on the compactification and vanishes at the limiting nodes. Its limiting integral would be zero, whereas both the original interior rule and the target integral are strictly positive on this test. This proves closedness and existence.

== 3.3　Continuation and normalization

The starting quadrature is nonsingular. Multiplying the continued weights back by $lambda$ gives positive mass $P(lambda)=O(lambda)<1$ for small positive parameters. Continue while $P<=1$. At any finite positive limiting parameter, node compactification and bounded masses give a subsequential limit. Nodes escaping to infinity contribute zero to every required derivative. Loss of a node, collision, zero weight and arrival at zero are all excluded by Sec. 3.1. At fixed $lambda$ the representation is unique by interpolation, so the branch extends unless it reaches unit mass.

Take any prescribed $s_j=s$. Under the tilted probabilities $frac(p_i e^(-a_i s),phi(s))$ the value and first derivative conditions and Jensen's inequality imply
$ P=phi(s)EE_s e^(s A)>=lambda/(lambda+s^2) exp((2s^2)/(lambda+s^2)). $
When $lambda>=s^2$ the right side exceeds one, since $(1-y)e^(2y)>1$ for $0<y<=1/2$. Thus normalization must occur.

At any probability solution take $L in V$ with $L(a_i)=1$ and $L'(a_i)=0$. Adjoining a constant increases the zero bound by one, so $1-L$ has exactly those double zeros and is positive elsewhere by its limit at infinity. Keep $L$ fixed and differentiate the moment equations along the local branch. The derivative of $sum_i p_i L(a_i)$ equals $P'$ at this point. Since $lambda partial_lambda F_(lambda,0)=F_(lambda,0)-F_(lambda,0)^2$, the jets on the right equal those of $phi-phi^2$. Expanding $L$ in the basis and taking an independent copy $A'$ yields
$ lambda P'=EE L(A)-EE L(A+A')=1-EE L(A+A')>0. $
The sum equals $2a_m$ with positive probability. Every probability solution therefore continues backwards with $P<1$ and cannot reach another unit crossing from that side. It cannot degenerate at a positive parameter either. Hence it coincides at small $lambda$ with the single initial branch. This proves uniqueness. The nonzero mass derivative makes the augmented Jacobian invertible. The implicit function theorem and Sec. 3.1 finish the proof. #h(1fr)$square$

As a check, imposing fourth-order contact at $s=1$ gives $p_2/p_1 approx 6.60081766$, $a_2/a_1 approx 3.61580925$ and $p_1 a_1^2 approx 0.18442977$. These reproduce Eqs. (14)–(16) of the preprint of \[2\], whose rate variable refers to the near-site clock.
#pagebreak()
= 4　Prescribing a sequence of switches
#boxth[Theorem 3.][For fixed $D>0$ every strictly increasing list of $m-1$ positive mean waiting times can be realized as the complete set of switches of one $m$-distance law, each with exactly two optimal rates. A smooth compactly supported density separated from zero can realize the same list.]

*Proof.* Start from Theorem 2 with $s_1>dots>s_m$ and all $h_i=1$. The $m$ nondegenerate minima persist as smooth branches $u_i (c,theta)$ of values $V_i (c,theta)$, where $theta$ comprises the distances and first $m-1$ probabilities. Together they contain all global optimizers for nearby laws and small nonnegative costs. Indeed the uniform lower distance bound excludes both tails, and outside small strictly convex neighborhoods a positive gap remains on the residual compact interval.

For small $0<d_1<dots<d_(m-1)$ impose
$ partial_s T_0 (s_i;theta)=0 quad (1<=i<=m), quad
 V_i (d_i,theta)=V_(i+1) (d_i,theta) quad (i<m). $
At the base point $d_i=0$ the branch value differentials are the fixed-site value differentials by stationarity. The Jacobian is invertible by Theorem 2. Indeed multiplication by nonzero factors preserves jet conditions by an invertible triangular change, and the normalization and first value equations eliminate the last probability and $lambda$. Thus these equations are solvable. Adjacent value differences have derivative $B(u_i)-B(u_(i+1))>0$ in cost, so their signs order the global branches on either side of each tie. Theorem 1 excludes any additional switch. Scaling distances by $K$ gives $T_c^("new") (s/K)=K^2 T_(c/K^2)^("old") (s)$. Taking $d_i=D C_i/K^2$ with sufficiently large $K$ realizes any requested waits $C_i$.

Before rescaling, replace each atom by $a_i+epsilon Z$ with $Z$ of smooth density supported in $[-1,1]$. Re-solve (12) for each small $epsilon$ by the same Jacobian. Outside the small-cost interval the atomic optima are unique and nondegenerate by saturation of (2). This persists on every fixed compact remaining cost interval by uniform convergence through two derivatives and compactness. For the tail take $z=s sqrt(c)$. With common support bounds $0<a<=A<=b$, the scaled objective is at least $a(z+1/z)$ and bounded above at $z=1$, confining optima to a fixed positive compact interval. There
$ frac(T_c (z/sqrt(c)),sqrt(c))=EE[A] (z+1/z)+O(c^(-1/2)) $
uniformly through two derivatives in $z$ by Taylor expansion. The leading term has uniformly positive curvature, giving a common tail of uniqueness. #h(1fr)$square$
#pagebreak()
= 5　High-order response and certified examples

Take one $2m$-fold global minimum at $s_0$ with Taylor coefficient $b>0$ at cost $c_0$. For this fixed law write $delta=c-c_0$. All optimizers approach $s_0$ by compactness. Balancing the leading terms of $T'_(c_0)+delta B'=0$ gives
$ s^* (c)-s_0=-op("sgn")(delta) ((B'(s_0) abs(delta))/(2m b))^(1/(2m-1))(1+o(1)). $
At zero cost use the right limit. The exponent is unchanged for $r=D s^2$. A maximally flat optimum excludes ties at all other costs by (2). This connects local expansions [4,10] to a global restriction. Such degeneracies require tuning. The conclusions use the free-line kernel and identical initial and restart laws. Bounded domains such as the ring [11] require a separate analysis.
#pic("inverse")
#cap[*Figure 2.* Two different three-distance laws, $D=1$. At $c=0.001$ the prescribed rates $0.04,1,25$ are exactly tied. A sixth-order optimum at $s_0=1$ and $c_0=0.01$ gives a fifth-root response. Symbols represent numerical solutions, and the dashed line gives the leading term.]

The accompanying data supply the complete numerical centers for these examples and their zero-cost counterparts. Let $G$ collect the normalization and jet residuals, $z_0$ the numerical center and $Y$ the midpoint of the inverse Jacobian there. On each infinity-norm ball $Q$ of radius $10^(-48)$ about its center, 320-bit Arb arithmetic gives
$ norm(Y G(z_0))_infinity<2 times 10^(-68), quad sup_(z in Q) norm(I-Y G'(z))_infinity<6 times 10^(-43). $
Hence $z mapsto z-Y G(z)$ is a contraction into the ball and $Y$ is invertible. The enclosures ensure positive ordered distances, positive weights and $c lambda<1$. Section 3.1 upgrades each verified root to a global statement. The common time in Fig. 2A is approximately 141.54355. In Fig. 2B the minimum time is 42.47934 and $b approx 6.13373$. The displayed approximations alone would be inadequate to establish exact ties.
#pagebreak()
== 5.1　Two jumps at fixed rational parameters

For $D=1$, $a=(2/5,12/5,11)$ and $p=frac((1,26,373),400)$, the two ties in Fig. 1 lie strictly inside the windows below. The last two columns enclose the corresponding coordinates.
#align(center)[#table(columns:(auto,auto,auto),align:center,
[Cost window],[Slow $s$],[Fast $s$],
[$[0.00514402379,0.00514402380]$],[$[0.99883,0.99885]$],[$[4.45687,4.45689]$],
[$[0.15082477323,0.15082477324]$],[$[0.20200,0.20201]$],[$[0.83685,0.83687]$])]
Uniformly over each window, $T_c>=a_1/s$ and $T_c>=(e^(a_1 s)-1)/s^2$ exclude $s$ outside $[0.001,64]$ by comparison with the slow midpoint. On the remaining region outside the two boxes, rational bisection with 160-bit Arb arithmetic verifies either a larger time than that trial or a strict sign for
$ s^3 phi^2 T'_c=s(1+c s^2)sum_i a_i p_i e^(-s a_i)-2phi(1-phi). $
At the left endpoint the entire slow box loses to the fast midpoint and at the right endpoint the reverse holds, using mean-value interval enclosures. The restricted minima are continuous, so each window contains a tie. Equation (2) excludes any other tie or extra contact. Expected failure counts drop from about 2369 to 130 and then from 93 to 6. Thus even a very rare near-target launch can dominate successful excursions, but that strategy is exceptionally sensitive to delay.

== References
#include "refs.typ"
