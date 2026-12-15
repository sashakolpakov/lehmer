# How much Padé approximation would cut off the degree tail?

A square-root saving in the degree of rational approximants to a series of determinant records would give a computable last degree. The approximant may change at each precision. The saving already holds at all but at most $2\lceil\sqrt X\rceil$ indices through $X$, unconditionally. A countermodel shows why an estimate at almost every index leaves the problem open.

## The degree series and the stopping rule

For each even $d\ge8$ take the finite list of monic irreducible reciprocal integer polynomials of degree $d$, with coefficient magnitudes at most $2^{d+1}$ and no root-of-unity quotient of distinct roots. Let $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$, where $\Delta_k$ is the Gram determinant of the first $k$ coefficient shifts. Let $C_d$ be the largest $\lceil1/(R(P)-1)\rceil$ on the list, zero at other or empty degrees. Write $B_N=\max(1,C_1,\ldots,C_N)$, with $B_0=1$. A uniform positive margin for $R$ is equivalent to boundedness of $B_N$. Each $B_N$ is computable by exact arithmetic. [Determinant reduction and finite enumeration](what-is-finite-in-the-determinant-gap.md)

Mark degree $n$ when $\lfloor\log_8 B_n\rfloor$ increases, and put $S(z)=\sum_{n\ {\rm marked}}z^n$ over $\mathbb F_2$. Multiple levels crossed at one degree give one mark. At precision $N$, let $q_N$ be the smallest $L\ge0$ for which there are polynomials $U,V$ over $\mathbb F_2$ with
```math
 V(0)=1,\qquad \deg U,\deg V\le L,\qquad
 V(z)S(z)-U(z)\equiv0\pmod{z^{N+1}} .
```
Take the zero polynomial to satisfy every upper degree bound. The polynomial truncation gives $q_N\le N$.

**Stopping rule.** Suppose one proves $q_N\le N-\sqrt N$ for every integer $N\ge N_0$. Put $Q=\max(16,N_0)$, $J=2\lceil\log_2 Q\rceil$ and $D=Q^{2^{J-1}}$. Then no degree above $D$ is marked. With $h=\lfloor\log_8 B_D\rfloor$, all admissible polynomials satisfy
```math
                  R(P)\ge 1+\frac{1}{8^{h+1}-1}.
```
It suffices for the estimate to hold at every marked $N\ge N_0$. In particular an estimate with a proved effective onset gives genuinely finite work. The uniform estimate at the marked degrees has yet to be proved.

To see the mechanism, let $u<v$ be successive marks and let $S_u$ be the polynomial truncation through $u$. For an approximant at $v$, the polynomial $U-VS_u$ has first nonzero coefficient at degree $v$, since $V(0)=1$. Its degree is at most $q_v+u$. Thus $q_v\ge v-u$. At a first mark $v$, the same calculation with the zero truncation gives $q_v=v$. The required saving therefore forces $v\le u^2$ and excludes a first mark at or beyond the onset.

Number the marks after $Q$ starting at one. The mark $v_j$, if present, satisfies $v_j\le Q^{2^j}$ and $B_{v_j}\ge 8^j$. At a mark one has $B_v=C_v$. The Gram bound $R(P)\ge M(P)^2$ and Voutier's estimate give
```math
 B_v\le 1+2\left(\frac{\ln v}{\ln\ln v}\right)^3 .
```
The function $x/\ln x$ increases for $x>e$, so at $j=J$ those two bounds would give
```math
 8^j\le 1+2\,8^j
      \left(\frac{\ln Q}{j\ln2+\ln\ln Q}\right)^3
 \le 1+8^j/4 <8^j .
```
There are at most $J-1$ later marks. The factor $\ln\ln v$ in the height estimate is what makes the square-root endpoint work. [Voutier, Theorem 1](https://arxiv.org/abs/1211.3110) · [Degree record series](a-degree-cutoff-from-a-generating-function-modulo-two.md)

## What can already be proved at almost every precision?

For any binary sequence $(s_i)$, integer $k\ge1$ and $N\ge k$, write $W_i=(s_i,\ldots,s_{i+k-1})$ and $i=N-k+1$. There is an exact equivalence
```math
     q_N\le N-k
     \quad\Longleftrightarrow\quad
     W_i\in\mathop{\mathrm{span}}_{\mathbb F_2}(W_1,\ldots,W_{i-1}).
```
Indeed, choose the coefficients of $V=1+\sum_{j=1}^{N-k}v_jz^j$. The last $k$ coefficients of $VS$ through $N$ vanish exactly when $W_i=\sum_{j=1}^{i-1}v_j W_{i-j}$. Taking $U$ to be the preceding coefficients then gives the approximant.

A failure increases the span dimension by one. Thus there are at most $k$ failures of this fixed saving over **all** $N\ge k$. More generally, for $0<\gamma<1$ put $k=\lceil X^\gamma\rceil$. Every failure of $q_N\le N-N^\gamma$ in $k\le N\le X$ is a failure for this fixed $k$. Counting also $N<k$ gives at most $2\lceil X^\gamma\rceil$ failures through $X$. This estimate applies to every binary sequence, including the determinant series.

There is a concrete application to the original base-two series, where the indicator records jumps in $\lfloor\log_2 B_n\rfloor$. Here $B_{55}=3$ and the series through degree 55 equals $z^8$. For $k=9$, its windows through that precision already span the first eight coordinate directions. If $v\ge56$ is the next mark, its new window is the ninth coordinate direction, and the test $q_N\le N-9$ fails at this one degree alone among all $N\ge56$. In fact $q_v=v-8$ by the gap bound and by taking $U=z^8$, $V=1+z^{v-8}$. If there is no later mark, every $N\ge56$ passes. Consequently proving the saving of nine for every $N\ge56$ would certify $R(P)\ge4/3$ in every admissible degree. Proving it merely for all sufficiently large $N$ is automatic and allows the exceptional degree to occur arbitrarily late. [Known degree-55 prefix and exact determinant checks](a-degree-cutoff-from-a-generating-function-modulo-two.md#the-known-prefix-and-an-infinite-class-where-the-identity-holds)

## Why a smaller power saving does not follow through the same argument

There is an infinite sequence of base-eight marks satisfying the arithmetic upper bound above for its integer budgets, for which $q_N\le N-N^\gamma$ at **every** sufficiently large $N$ for every fixed $0<\gamma<1/2$. This is a model sequence of integers. Realizing it by the determinant lists would be a separate arithmetic assertion.

Take $n_j=2^{j2^j}$ for all $j$ beyond an arbitrarily large starting index, set the budget to $8^j$ at $n_j$ and keep it constant up to the next mark. One may start with any prescribed finite prefix of budgets satisfying the envelope and keep the last budget until the construction begins. Since $\ln n_j/\ln\ln n_j\sim2^j$, the budgets fit the height envelope at all sufficiently large indices. At successive late marks write $w=n_{j-2}$, $u=n_{j-1}$, $v=n_j$. Then $w=o(u)$, $u=o(v)$ and $u=v^{1/2-1/(2j)}$. In particular $v^\gamma=o(u)$.

For $v\le N<2v-u$ take
```math
       V=1+z^{v-u},\qquad U=V S_u+z^v .
```
The two terms of degree $v$ cancel in $U$. The numerator and denominator both have degree at most $v-u+w$ for all large $j$. Their first possible discrepancy with $VS$ after precision $v$ is at $2v-u$. Hence $q_N\le v-u+w\le v-v^\gamma\le N-N^\gamma$. For $2v-u\le N<n_{j+1}$ the polynomial truncation through $v$ already gives $q_N\le v\le N-N^\gamma$. This proves sharpness of the power $1/2$ for an argument using only the base-eight budget envelope.

For an actual infinite class where the tail is known, all noncyclotomic factors of Pisot shifts of order at least three have $R(P)>4/3$. Their base-two degree series on this list is exactly $z^8$. For the stronger threshold $R(P)\le(61/50)^2$ the counting series for distinct such factors is $z^{10}+z^{18}$, so degree 18 is the last one to check. [Finite computation and proof of exhaustiveness](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)
