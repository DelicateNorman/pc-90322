# GHZ to W: optimal fidelity at high output rates and a communication converse

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90322 / Partial solution / 18 December 2026

## 1. Results

Use logs to base two, binary entropy $h$, and the cost coordinate $a=n/m$
(input GHZ states **per target W**), reciprocal to the output rate in [1].
Let $F(n,m)$ be the supremum of $\langle w|\rho|w\rangle$ for
$|w\rangle=|W\rangle^{\otimes m}$ and unconditional output $\rho$ of
trace-preserving LOCC on $n$ GHZ states. Put
$$
 |W\rangle=(|100\rangle+|010\rangle+|001\rangle)/\sqrt3,\qquad
 |{\rm GHZ}\rangle=(|000\rangle+|111\rangle)/\sqrt2 .
$$
Write $F_0$ for the same problem when Charlie can receive messages
but cannot send any. Alice and Bob may communicate in either direction.
No other shared resource is given. Define
$$
 G=\log(9/4),\quad H=h(1/3),\quad J=h(1/\sqrt5),\quad
 \phi=(1+\sqrt5)/2,\quad c=G-H=\log3-4/3.
$$

**Theorem 1 (unrestricted fidelity).** For all $n\ge0,m\ge1$,
$$
 F_0(n,m)\le F(n,m)\le\min\{1,2^{n-mG}\}.
$$
As $m\to\infty$, if $\limsup n/m<H$, both fidelities divided by
$2^{n-mG}$ tend to one. If $n/m\to H$, both have exponent
$G-H$ per target. In [1]'s coordinates, for every fixed output rate
$R\ge 1/H$ the exact exponent per input is $RG-1$.

**Theorem 2 (no outgoing message from Charlie).** For $n/m\to a$
and $m\to\infty$,
$$
 \lim -m^{-1}\log F_0(n,m)=
 \begin{cases}
 G-a,& 0\le a\le H,\\
 -a-g(h^{-1}(a)),& H<a<J,\\
 \log(3/\phi^2),&a\ge J,
 \end{cases}                                                   \tag{1}
$$
where $h^{-1}$ takes values in $[0,1/2]$ and
$g(q)=(1+q)\log(1+q)-q\log q-2q-\log3$, with $0\log0=0$.
For every $n\ge m$, $F_0(n,m)=(\phi^2/3)^m$ exactly.

**Theorem 3 (communication).** At vanishing error, each party must
send at least $(c-o(1))m$ classical bits in the worst case, even with
arbitrarily many GHZ states. Section 6 gives the communication
convention, an exponential converse below $c$ and a Gaussian bound
on the $\sqrt m$ scale.

These results do **not** determine the vanishing-error rate. In
particular, the known upper endpoint $1/G$ is unchanged.

\newpage

## 2. Product overlaps and an all-protocol upper bound

**Prior work.** The geometric bound uses strong additivity for nonnegative
states [2, Theorem 5 and Proposition 12]. We give a short proof for the
whole tilted family needed below. Our sign construction uses coherent
label erasure as in [3, Supplement S6.2], with product entries and no
Bell pairs. Its objective is fidelity with a pure target, not the
probability of obtaining that target exactly on designated successful
branches as in [4, Examples 4.7 and 5.4]. In particular an exponentially
small overlap can be positive even if exact success is impossible.

**Tilted product overlap.** Put $D=2^n$, so the input vector is
$D^{-1/2}\sum_{i=1}^D |iii\rangle$. For local unit vectors $u,v$ on
Alice's and Bob's $m$ qubits put
$$
 x(u,v)=(\langle u|\otimes\langle v|\otimes I)|w\rangle,
 \qquad T_z=\operatorname{diag}(1,\sqrt z)^{\otimes m}.
$$
For $0<z\le2$,
$$
 \sup_{u,v}\|T_z x(u,v)\|^2=\lambda(z)^m,\qquad
 \lambda(z)=4/[3(4-z)].                                      \tag{2}
$$
Indeed this is the squared product overlap of the tilted tensor,
maximizing also over Charlie's unit vector. For a single copy we
may take absolute values since the entries are nonnegative. With
Charlie's vector fixed the real bilinear form in $u,v$ is symmetric.
Its norm is attained on equal vectors by the spectral theorem and
entrywise nonnegativity. With $p=|u_0|^2$, optimizing Charlie gives
$[4p(1-p)+zp^2]/3$, maximal at $p=2/(4-z)$.
For the induction, expand each of three arbitrary local vectors in
its first qubit. Each residual contraction is bounded by the
$(m-1)$-copy product norm times the three slice norms. Sum with
the nonnegative first-copy coefficients; the vectors of slice norms
are unit. Tensor products give the reverse inequality. This also
proves the endpoint by continuity at $z=0$.

**Unrestricted upper bound.** Dephase the GHZ input in its $D$ labels.
The original projector is bounded above in positive order by $D$
times the resulting separable state. Any LOCC channel preserves the
order and separability, also under limits. Testing $|w\rangle$ and
using (2) at $z=1$ gives $F\le D(4/9)^m$. For the trace norm convention
in [1], $2(1-F)\le\|\rho-|w\rangle\langle w|\|_1$ when $F$ bounds
the output overlap, by measuring the target projector. This gives
an exponential strong converse above $1/G$. Sharpness at high
output rates will follow from a trace-preserving protocol.

\newpage

## 3. A coherent list and two finite upper bounds

Write $\|L\|_*$ for the sum of singular values. We claim
$$
 F_0(n,m)=\max\|L\|_*^2,\qquad
 L=[\sqrt{p_i}\,x(u_i,v_i)]_{i=1}^D ,                          \tag{3}
$$
where the maximum ranges over probability vectors and unit local
vectors. The brackets denote columns.

**Upper bound.** Charlie can defer his entire operation: conditionally
on the incoming transcript it is a channel on his input, since no
information returns. Refine Alice and Bob's instrument down to
individual product Kraus operators, including Kraus indices for
discarded systems. Conditioned on any nonzero branch their normalized
joint vector with Charlie before his channel has form
$$
 \sum_i\sqrt{p_i}|u_i\rangle |v_i\rangle |i\rangle.
$$
Indeed each label yields a product vector, and Charlie's labels stay
orthogonal. Allow him to know the whole refinement. Realize his
channel by an isometry $V$ with an environment. Output overlap is the
squared norm after contracting with $\langle w|$; this equals the
largest squared overlap with $|w\rangle|e\rangle$ over unit
environment vectors. For fixed $e$ the amplitude is
$\operatorname{tr}(L^*K)$ with $K=(I\otimes\langle e|)V$ a contraction.
It is at most $\|L\|_*$, by singular value decomposition. This holds
before averaging and also for limits of such protocols.

**Attainment.** Alice first changes the uniform weights to $p_i$.
Use $D$ diagonal Kraus operators with entries $\sqrt{p_{i+\ell}}$
(indices cyclic), broadcast $\ell$, and have everyone relabel
$i\mapsto i+\ell$. Completeness follows by summing over shifts;
each shift has probability $1/D$. Alice and Bob locally append the
two vectors controlled by their labels. They measure their labels
in Fourier bases and send the outcomes to Charlie, who removes the
resulting linear phase. Every branch now has the vector above.
A maximizing contraction $K$ from the singular value decomposition
is a block of an isometry (append a block with Gram $I-K^*K$,
enlarging the environment if necessary). Thus Charlie attains (3)
after discarding the environment.

**Two bounds.** First, $(2)$ and trace-norm duality give
$\|L\|_*\le\|T_z^{-1}\|_F\|T_zL\|_F$, hence
$$
 F_0(n,m)\le[(1+1/z)\lambda(z)]^m=(\phi^2/3)^m
 \quad\text{at }z=2/\phi .                                  \tag{4}
$$
Second, let $P_k$ project Charlie onto weight $k$. With $q=k/m$,
$$
 \|P_k x(u,v)\|^2\le\inf_{0<z\le2}z^{-k}\lambda(z)^m
 =2^{mg(q)},                                                \tag{5}
$$
by substituting $z=4q/(1+q)$, using the limit at $q=0$.

\newpage

## 4. Matching the exponent with sign words

Let $B_k=\binom mk$, $D=2^n$ and
$$
 M=\max_{0\le k\le m}\min(D,B_k)\,2^{mg(k/m)} .
$$
We show the following finite comparison:
$$
 \frac{M}{2(m+1)}\le F_0(n,m)\le (m+1)^2 M .                 \tag{6}
$$
Indeed $\operatorname{rank}(P_k L)\le\min(D,B_k)$ and (5) controls
its squared Frobenius norm. The upper bound follows by Cauchy--Schwarz
on the singular values and the triangle inequality across $k$.

**Lower bound.** Fix $k$, $q=k/m$, $p=(1+q)/2$. Use equally weighted
words $s_i\in\{-1,1\}^m$ and
$$
 u_i=v_i=\bigotimes_{j=1}^m
  \left(\sqrt p\,|0\rangle+s_{ij}\sqrt{1-p}\,|1\rangle\right).
$$
The conditional column before division by $\sqrt D$ is
$$
 x_i=\bigotimes_j
  \frac{2s_{ij}\sqrt{p(1-p)}\,|0\rangle+p|1\rangle}{\sqrt3}.
                                                                    \tag{7}
$$
On weight $k$ its squared norm is
$$
 b_k=B_k\,3^{-m}[4p(1-p)]^{m-k}p^{2k}
 =B_k\,2^{-mh(q)}\,2^{mg(q)} .
$$
Use the continuous endpoint convention. The binomial mass at the
mode $k$ under parameter $q$ is at least $1/(m+1)$ and at most one;
thus $2^{mg(q)}/(m+1)\le b_k\le2^{mg(q)}$.

For independent uniform signs, $y_i=P_k x_i/\sqrt{b_k}$ are unit
vectors with second moment $P_k/B_k$: different coordinates
correspond to distinct sign characters on the zero positions.
For $Y=[y_i]$ and $S=Y^*Y$,
$$
 \operatorname{tr}S=D,\qquad
 \mathbb E\operatorname{tr}S^2=D+D(D-1)/B_k.
$$
Fix a list with second trace at most its mean. Hölder on the singular
values gives $\|Y\|_*^2\ge(\operatorname{tr}S)^3/\operatorname{tr}S^2$
(use $\sum s_i^2\le(\sum s_i)^{2/3}(\sum s_i^4)^{1/3}$).
Consequently
$$
 F_0\ge\|P_k L\|_*^2
 \ge\frac{D b_k}{1+(D-1)/B_k}\ge \tfrac12 b_k\min(D,B_k).
$$
This proves (6). The projection is used only to lower-bound the
trace norm. No run is postselected.

\newpage

## 5. The switches, relative sharpness and a finite protocol

**Maximization.** From (6) and $2^{mh(q)}/(m+1)\le B_k\le2^{mh(q)}$,
the limit of $m^{-1}\log F_0$ is
$\max_{0\le q\le1}[g(q)+\min(a,h(q))]$, by continuity and grid
density. The derivatives of $g$ and $g+h$ are respectively
$$
 \log\frac{1+q}{4q},\qquad \log\frac{1-q^2}{4q^2}.
$$
Both functions increase up to $1/3$ and decrease after $1/\sqrt5$,
so we can restrict the minimum of $g+a$ and $g+h$ to this interval.
Here $g$ decreases and $g+h$ increases. The optimum is $1/3$
for $a\le H$, $1/\sqrt5$ for $a\ge J$, and the unique crossing
otherwise. Substitution gives $g(1/3)=-G$ and
$(g+h)(1/\sqrt5)=\log(\phi^2/3)$, proving (1).
Together with §2 this gives the unrestricted exponent up to and
including $a=H$. For $m=\lfloor Rn\rfloor$, the exponent per input
is multiplied by $R$.

**Relative sharpness below $H$.** Take $p=2/3$ in (7). The squared
column norm is $(4/9)^m$. The second moment of the normalized column
is diagonal with probabilities $\mu$ of $m$ independent Bernoulli
bits of parameter $1/3$, by sign orthogonality. For
$\limsup n/m<H$, choose $\delta>0$ with $n/m\le H-2\delta$ eventually.
Restrict to coordinates with $\mu(x)\le2^{-m(H-\delta)}$.
Their mass $b$ tends to one by the law of large numbers for
$-\log\mu(x)$. Every column retains the same fraction $b$.
On renormalizing, the second moment has trace one and largest
eigenvalue at most $2^{-m(H-\delta)}/b$. In the previous second
moment proof replace $1/B_k$ by the purity of this new second moment,
at most the stated eigenvalue. We obtain
$$
 F_0\ \ge\ D(4/9)^m
 \frac{b}{1+(D-1)2^{-m(H-\delta)}/b} .
$$
The fraction tends to one. This proves Theorem 1 including bounded
$n$; the construction is deterministic once the list has been chosen.

**Exact finite value at $n\ge m$.** Discard surplus GHZ states.
For one target take $p=(5+\sqrt5)/10$, $u_\pm=\sqrt p|0\rangle
\pm\sqrt{1-p}|1\rangle$. Alice and Bob use the two Kraus matrices
$[u_+,(-1)^j u_-]/\sqrt2$, $j=0,1$, independently. Their effects
sum to the identity. Charlie cancels the parity phase on his second
basis vector and maps the two basis vectors to
$(|0\rangle+|1\rangle)/\sqrt2$ and $(-|0\rangle+|1\rangle)/\sqrt2$.
All four joint outcomes have probability $1/4$ and, by (7), normalized
squared overlap $(2\sqrt{p(1-p)}+p)^2/3=\phi^2/3$. Tensoring meets
(4), completing Theorem 2.

\newpage

## 6. A necessary outbound budget for each party

Use a classical protocol tree with binary transmissions and public
scheduling (a broadcast bit counts once). Count every outgoing choice,
including any information conveyed by timing, routing or stopping.
Equivalently, used below is the following simulation property: with
an agreed random tape, guessing the first $\ell$ outgoing bits of
Charlie correctly simulates every branch sending at most $\ell$ such
bits with probability at least $2^{-\ell}$. Incoming communication,
round count and the other two parties' budgets are unrestricted.
No communication cost is assumed in Theorems 1 and 2.

Write $\rho_{\le\ell}$ for the subnormalized output on histories with
at most $\ell$ bits from Charlie. There exists an output $\tau$ with
Charlie sending nothing such that
$$
 \rho_{\le\ell}\ \le\ 2^\ell \tau .                          \tag{8}
$$
Indeed Alice and Bob generate a shared random $\ell$-bit tape and
provide a copy to Charlie. Replace his replies by the guesses. He
performs his original instruments locally, retaining his actual outcomes.
On a mismatch he may locally discard and prepare a fixed state. If more
bits are required, terminate with dummy outputs. On consistent histories
the original branch operators are unchanged. Each short history thus
contributes with at least the stated factor, and all other contributions
are positive. This proof allows adaptive, variable-length protocols.
For an almost surely terminating tree one can first truncate, keeping
only completed short histories and using dummy outputs elsewhere, and
pass to the limit in the bounds below.

Put $f=g+h$, so $f(1/3)=-c$ and $f'(1/3)=1$. Using (5) and
$\operatorname{rank}(P_k L)\le B_k$ in the upper-bound argument of
(3), now with unnormalized target $w_k=P_k w$ on Charlie's register,
gives
$$
 \langle w_k|\rho_{\le\ell}|w_k\rangle\le 2^{\ell+mf(k/m)}.
$$
For $K\le m/3$, and also up to $K\le m/\sqrt5$ since $f$ is increasing
there, the triangle inequality for the seminorm induced by the output
gives, with $B\sim{\rm Bin}(m,1/3)$,
$$
 \sqrt{\langle w|\rho_{\le\ell}|w\rangle}
 \le(m+1)2^{(\ell+mf(K/m))/2}+\sqrt{\Pr(B>K)}.              \tag{9}
$$

Here the last term bounds the omitted vector norm because
$\rho_{\le\ell}\le I$ and the target's Charlie weight has law $B$.

If $\ell/m\le c-\epsilon$ for any fixed $\epsilon>0$, choose
$K=\lfloor(1/3+\eta)m\rfloor$ for sufficiently small fixed $\eta>0$.
Both terms decay exponentially by continuity and the binomial tail
bound. With a hard cap this proves the exponential converse. Without
a cap the remaining overlap is at most the probability of longer
histories. Thus if fidelity tends to one each party exceeds
$(c-\epsilon)m$ bits with probability tending to one, also implying
the claimed lower bound in expectation. Permutation symmetry allows
the argument for each sender.

\newpage

## 7. Critical window and checks

**Gaussian bound.** Suppose Charlie sends at most
$\ell=cm+s\sqrt m+o(\sqrt m)$ bits on every branch, with $s$ fixed.
For any $\delta>0$ set $K=\lfloor m/3-(s+\delta)\sqrt m\rfloor$.
It is in the allowed range for sufficiently large $m$. Taylor
expansion of $f$ in (9) gives
$\ell+mf(K/m)=-\delta\sqrt m+o(\sqrt m)$.
The first term tends to zero. By the central limit theorem the
binomial tail tends to $\Phi(3(s+\delta)/\sqrt2)$, where $\Phi$
is the standard normal distribution function. Sending $\delta$
down to zero proves
$$
 \limsup_{m\to\infty}\langle w|\rho|w\rangle
 \ \le\ \Phi(3s/\sqrt2).
$$
In particular a hard cap $cm+o(\sqrt m)$ permits at most $1/2$
limiting upper fidelity. This is a necessary bound, with no claim of
achievability for constrained communication. The constant $c$ agrees
with the difference between the tripartite and cut values for W in
[2, Table 3]; the proof uses no continuity estimate for mixed-state
entanglement.

**Checks.** The finite certificate is for $n=m=1$, and the four
product Kraus operators are the leaves described in §5. The
proposal program [1] can check the sum of their effects and the
resulting state. In particular the fidelity is
$(3+\sqrt5)/6\simeq0.872678$ and the trace-norm error is
$2\sqrt{1-(3+\sqrt5)/6}$ since every normalized branch has the
same pure output. This is exact optimality for a silent Charlie,
not a proof of unrestricted single-copy optimality. For comparison
the unrestricted product bound is $8/9$. The distinction between
these two optimizations also applies to (1) beyond $H$.

The accompanying computations compare the analytic exponent against
a direct type optimization, check the conditional contractions on
complex inputs, and reconstruct the coherent-list bound with sign
words. They are diagnostics; the limits follow analytically.

## References

1. Q. Qian, [PC-90322, statement and calibration program](https://github.com/OpenRSI-Foundation/physics-commons/issues/2936).
2. H. Zhu, L. Chen and M. Hayashi, [Additivity and non-additivity of multipartite entanglement measures](https://arxiv.org/abs/1002.2511), Theorem 5, Proposition 12 and Table 3.
3. J. Gu, C. Wang and X. Qiu, [No finite reversible entanglement-generating set for three-qubit pure states](https://arxiv.org/abs/2612.22293), Supplement S6.2, in particular (S263)–(S267) and the Fourier erasure step.
4. D. Bugár and P. Vrana, [Error exponents for entanglement transformations from degenerations](https://arxiv.org/abs/2409.01130), Examples 4.7 and 5.4.
