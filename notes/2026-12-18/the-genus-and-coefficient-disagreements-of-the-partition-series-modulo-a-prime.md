# The genus and coefficient disagreements of the partition series modulo a prime

Let $S$ be either the set $S_0$ of all positive odd integers or a finite set of positive odd integers containing one. Define
~~~math
 P_S(x)=\prod_{m\in S}(1+x^m)^{24},\qquad
 Z_n(S)=[x^n]P_S(x)^n,\qquad F_S(z)=\sum_{n\ge0}Z_n(S)z^n .
~~~
Write $F_0=F_{S_0}$. For every prime $p=4t+1\ge13$, reducing $F_0$ modulo $p$ gives a function field of genus $(t-1)^2$ over $\mathbb F_p$. Every finite $S$ gives genus zero. For every finite $S$ and all sufficiently large $X$,
~~~math
 E_{S,p}(X):=\#\{0\le n\le X: Z_n(S)\not\equiv Z_n(S_0)\pmod p\}
       \gg_{S,p} X^{\log_p(p-2)}.                                      \tag{1}
~~~
At $p=13$ the congruence failures in fact have positive lower density for each finite selector, by (4) below. The exponent in (1) is independent of the first omission. At $p=13$ it is $\ln(11)/\ln(13)>0.93$. For any fixed $\epsilon>0$ a sufficiently large fixed prime $p\equiv1\pmod4$ gives exponent greater than $1-\epsilon$.

For the arithmetic application, let $G_m$ minimize $`2^{\deg P}\|P^{[m]}\|_1`$ over the monic minimal polynomials of nontorsion units, where the roots of $P^{[m]}$ are the $`m`$th powers of those of $P$ with multiplicities. At a fixed $0<s\le\ln2$, retain the odd $m$ with $G_m\ge e^{sm}$. Since $`M(P)^m\le\|P^{[m]}\|_1\le2^{\deg P}M(P)^m`$, this selector is full if $\inf_P\ln M(P)\ge s$ and finite otherwise. By (4) it therefore suffices to prove $E_{S,13}(X)=o(X)$ along one sequence tending to infinity. Such an upper bound from the minimum scores remains open. [Score selector and the characteristic-zero modular form](the-modular-form-of-the-positive-partition-counts-and-its-first-branch-point.md)

## The two function fields

Use the integers $b_n=[z^n](1-8z)^{-1/4}$. The level-two period identity, obtained by a quadratic transformation of the complete elliptic integral, is
~~~math
 H(z)=\sum_{n\ge0} b_n^2 z^n,\qquad
            F_0(z)=(1-64z)^{-1/2}H(z)^{-2}.
~~~
All series have constant term one. [Derivation and integrality](the-first-nonsquare-coefficient-of-the-positive-partition-period.md#a-hypergeometric-function-for-the-full-set) · [Gauss quadratic transformation](https://dlmf.nist.gov/15.8.E14) · [Hypergeometric evaluation of the elliptic integral](https://dlmf.nist.gov/19.5.E1)

From now on work modulo $p$. Writing $b(z)=\sum b_nz^n$, its fourth power and constant coefficient give $b(z)=(1-8z)^t b(z)^p$. Comparing coefficients at $pn+i$ for $0\le i<p$, then squaring, shows $H(z)=A(z)H(z)^p$, where
~~~math
 A(z)=A_t(64z),\qquad A_t(w)=\sum_{i=0}^t\binom{t}{i}^2w^i.
~~~
It follows that
~~~math
                    F_0(z)^{2t}=\frac{A(z)}{(1-64z)^t}.                 \tag{2}
~~~
Here $A_t(0)=1$ and $A_t(1)=\binom{2t}{t}\ne0$ in $\mathbb F_p$. The binomial recurrence verifies
~~~math
 w(1-w)A_t''+[1+(2t-1)w]A_t'-t^2A_t=0.
~~~
At a root other than $0,1$ of multiplicity $2\le m\le t<p$, the first term would have a nonzero coefficient of order $m-2$ and the other terms have higher order. Thus all $t$ roots are simple.

Over the algebraic closure of $\mathbb F_p$, (2) has degree $2t$ by Eisenstein at a simple zero of $A$. Each such zero is totally ramified. The pole at $z=1/64$ has order $t$, hence has $t$ preimages of ramification index two. At infinity the quotient is finite and nonzero. These exhaust ramification since $p\nmid2t$. The tame Riemann–Hurwitz formula gives $2g-2=-4t+t(2t-1)+t=2t(t-2)$. At $p=13$, (2) becomes
~~~math
              (1+z)^3 F_0(z)^6=(1-z)(1-8z+z^2),\qquad g=4.              \tag{3}
~~~

For finite $S$, put $z=x/P_S(x)$ and take the inverse at $x=0$. Lagrange inversion in characteristic zero gives $F_S(z)=1/(1-xP_S'(x)/P_S(x))$, an integral series identity that reduces at every prime. Thus $\mathbb F_p(z,F_S)$ is intermediate between $\mathbb F_p(z)$ and the rational field $\mathbb F_p(x)$. Lüroth's theorem gives genus zero. Consequently (3) for the candidate series characterizes the full selector. If $M$ is the first missing odd part, the raw differences $Z_n(S_0)-Z_n(S)$ first occur at $n=M$ over the integers, with value $24M$. At $M+1$ their value is $[24(M+1)]^2$, from choosing one $M$ and one $1$. In (3) the power map has derivative $6$ at constant term one, a unit. Its first nonzero discrepancy modulo $13$ therefore occurs exactly at $M$ if $13\nmid M$ and at $M+1$ otherwise.

## Many disagreements at each large scale

For $0\le i<p$ let $\Lambda_i$ read the coefficients in the progression $pn+i$. Each series $U$ over $\mathbb F_p$ satisfies $U=\sum_{i=0}^{p-1}z^i(\Lambda_i U)^p$. Put $G=F_0/A$. By (2),
~~~math
             G=D G^p,\qquad D=A^{p-3}(1-64z)^{2t},\qquad \deg D=t(p-1).
~~~
Since $F_0=AG$, every iterated section of $F_0$ has the form $J(z)G$ with $\deg J\le t$, allowing $J=0$. Indeed its immediate sections are $(\Lambda_i(JD))G$ and $\deg(JD)\le tp$.

Every nonzero state of this form has at least $p-2$ nonzero immediate sections. Choose a root $\alpha$ of $A$ of multiplicity at most one in $J$. Such a root exists because $A$ has $t$ simple roots and $\deg J\le t$. Then $JD$ has multiplicity $m=p-3$ or $p-2$ at $\alpha$. Reducing
~~~math
                  JD=\sum_{i=0}^{p-1}z^i(\Lambda_i(JD))^p
~~~
modulo $(z-\alpha)^p$ replaces every factor $(\Lambda_i(JD))^p$ by its value at $\alpha$. The resulting polynomial of degree below $p$ has exact multiplicity $m$ there. A polynomial of degree below $p$ with $k$ nonzero monomials has multiplicity at most $k-1$ at a nonzero root. Indeed its derivatives of orders zero through $k-1$ there give, after rescaling, the evaluation matrix of the monic falling factorials of degrees zero through $k-1$ at the distinct exponents. Its determinant is Vandermonde and nonzero in characteristic $p$. Thus at least $m+1\ge p-2$ immediate sections are nonzero. At the initial state $J=A$ the lower bound is $p-1$.

Every section of $F_S$ for finite $S$ lies in $\mathbb F_p(x)$, in the embedding given by $x=x(z)$. Indeed $z=x/P_S(x)=x+O(x^2)$ is a separating variable. Thus $1,z,\ldots,z^{p-1}$ is a basis of $\mathbb F_p(x)$ over $\mathbb F_p(x)^p$, giving the same unique section decomposition there and in $\mathbb F_p((z))$. Iterating preserves the rational field. The set of these sections is finite by the finite-kernel form of Christol's theorem since $F_S$ is algebraic. [Christol, Kamae, Mendès France and Rauzy, Theorem 1](https://www.numdam.org/item/BSMF_1980__108__401_0/)

For every nonzero full state $JG$ the field $\mathbb F_p(z,JG)$ equals $\mathbb F_p(z,F_0)$ and has positive genus. Such a state differs from every state of the finite selector by Lüroth's theorem. Both families of states are finite, so there is $B=B(S,p)$ such that every pair with nonzero full state differs at some index below $B$. After $r$ successive sections, at least $(p-2)^r$ of the $p^r$ residue classes have nonzero full state. In each of them there is therefore a differing coefficient below $(B+1)p^r$. These indices are distinct modulo $p^r$. Taking the largest $r$ with $(B+1)p^r\le X$ proves (1).

## Positive lower density at the single prime thirteen

At $p=13$ every finite selector satisfies the stronger bound
~~~math
                         \liminf_{X\to\infty}\frac{E_{S,13}(X)}{X}>0.    \tag{4}
~~~
Here the lower bound may depend on $S$. Thus density-one agreement with the full sequence at this one modulus, even along one unbounded sequence of cutoffs, would suffice to prove the gap. The earlier all-prime exponent gives an analytical argument requiring only simple roots. For (4) one can certify every section on a three-dimensional space by exact identities over $\mathbb F_{13}$.

Write $A=1-9z+9z^2-z^3$, $D=A^{10}(1+z)^6$, and $d_n=[z^n]D$, zero outside $[0,36]$. On the space of polynomials of degree at most two the linear map $J\mapsto\Lambda_i(JD)$ has matrix $T_i=(d_{13k+i-j})_{0\le k,j\le2}$ in the basis $1,z,z^2$. All thirteen maps preserve that space since $\deg(JD)\le38$. They are invertible. For a short verification, $d_{36-n}=d_n$ by reciprocity, and the identity $DA^3=A(z^{13})(1+z)^6$ gives
~~~math
 (d_0,\ldots,d_{18})=(1,7,12,10,6,1,5,11,0,3,9,0,8,7,12,11,12,2,0).
~~~
Substituting in the three-by-three determinants gives
~~~math
 (\det T_0,\ldots,\det T_6)=(12,1,7,11,5,1,4),\qquad
                  \det T_{12-i}=\det T_i .
~~~
The latter identity also follows by reversing both rows and columns. For the initial polynomial $J=A$, the zero-digit section gives $A$ again, since $Z_{13n}(S_0)\equiv Z_n(S_0)$ by Frobenius. For $1\le i\le12$ the polynomial $\Lambda_i(AD)$ has degree at most two, and its constant coefficients in that order are
~~~math
                     (11,10,3,4,12,1,8,10,6,10,11,8).
~~~
Hence *every* full section is nonzero at every depth. Applying the previous completion argument now produces at least $13^r$ distinct disagreements below $(B+1)13^r$ for every $r$. This proves (4). In particular the outstanding estimate can be written $\liminf_X E_{S,13}(X)/X=0$ for the arithmetic selector at one fixed $s>0$.

## Exact residue frequencies of the full series modulo thirteen

The constant coefficients of all nonzero polynomial states of degree at most two have exactly their uniform frequencies in the full sequence. In particular the natural density of $Z_n(S_0)\equiv0\pmod{13}$ is $14/183$, and the nonzero residues together have density $169/183$. Each particular nonzero residue has density $169/2196$.

To see transitivity directly, the digit two acts by
~~~math
 T_2=\begin{pmatrix}12&7&1\\11&12&7\\0&3&9\end{pmatrix},\qquad
 f(v)=\det(vI-T_2)=v^3+6v^2+2v+6.
~~~
The remainders in the Euclidean algorithm starting with $v^{13}-v,f$ are $8v^2+4v+5$, $10v+5$, and $5$. Thus the cubic is irreducible. Its root $u$ acts by multiplication on $\mathbb F_{13^3}$. Its norm $u^{183}=7$ satisfies $7^6=-1$ and $7^4=9$ in $\mathbb F_{13}$. Consequently its order divides neither $1098$ nor $732$. If its order divided $36$, then $u^{183}=u^3=7$, contradicting the displayed minimal polynomial. Since $2196=2^2\cdot3^2\cdot61$, its order is $2196$. Thus $T_2$ alone permutes the nonzero vectors transitively.

The digit zero fixes $(1,12,8)^{\mathsf T}$, since $T_0$ has rows $(1,0,0),(7,8,0),(9,0,8)$. Applying an independent uniform digit at each step therefore gives an irreducible aperiodic finite Markov chain. Its transition matrix is doubly stochastic because all thirteen maps are invertible. Its law converges to uniform on the $2196$ nonzero vectors. The initial degree-three state stays there only while every digit is zero, then enters this chain. In a block $[a13^r,(a+1)13^r)$ the $r$ low digits are uniformly distributed. The remaining fixed high digits of $a$ act by permutations on the three-dimensional states, so the error in convergence to uniform tends to zero uniformly in $a$. For general $X$, choose $r=\lfloor(\log_{13}X)/2\rfloor$ and partition $[0,X)$ into such blocks with one remainder of length below $13^r$. This proves the claimed natural frequencies, since $13^2-1$ of the nonzero vectors have constant coordinate zero and exactly $13^2$ have each specified nonzero constant coordinate.
