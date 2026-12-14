# Separating ordinary words in one prescribed fiber

Write $Y_n(z)$ for the set of values at $z$ of the $2^n$ binary polynomials of degree less than $n$, including zero. Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with monic minimal polynomial $P$ and $H=\ln M(P)$. Assume every positive power of $\alpha$ generates $K=\mathbb Q(\alpha)$ and that its class is primitive in the free abelian group $\mathcal O_K^\times/\mu(K)$. Here $\mu(K)$ is the group of roots of unity in $K$.

Fix $B>0$. Consider any sequence with $H\to0$, $n\ge d$ and $d\ln(6n)=o(nH)$. Choose any threshold $`0<h_*\le H`$ with $`h_*/H\to1`$. Every largest fiber at $\alpha$ contains a list $C$ of distinct ordinary binary words with

```math
                       \ln |C|=(1-o(1))nH.                              \tag{1}
```

All its words have the **same** value at $\alpha$. For every other monic irreducible nontorsion unit polynomial $Q\ne P$ with $`\ln M(Q)\ge h_*`$, their values at a root of $Q$ satisfy the following simultaneous bounds.

* If $\ln M(Q)\le B$, every value is distinct.
* At any $\ln M(Q)>B$, at most one unordered pair of words has equal values.
* Every value is distinct whenever a positive power of a root of $Q$ is a nonzero integral power of a conjugate of $\alpha$ times a root of unity. This conclusion holds for all such $Q\ne P$.

Moreover, $P$ divides every pair difference with multiplicity exactly one. The same construction works for **any** fiber of fair-word mass at least $\exp(-(1+o(1))nH)$. A random fair word belongs to such a fiber with probability tending to one. The list can depend on the fiber and on $B$.

The exponent in (1) is sharp. The algebraic unit $-\alpha$ is on the indicated division line, and it cannot be a conjugate of $\alpha$. Otherwise two conjugates would have the same square, contradicting $\mathbb Q(\alpha^2)=K$. Its degree and Mahler measure equal those of $\alpha$. Injectivity there bounds the list by $|Y_n(-\alpha)|\le (6n)^d e^{nH}$. The embedding-box bound also gives $|Y_n(\alpha)|\le(6n)^d e^{nH}$, so a largest fiber has fair-word mass at least $(6n)^{-d}e^{-nH}$. Fibers of mass smaller than $e^{-nH-d\ln(6n)-\sqrt{nH}}$ together have mass at most $e^{-\sqrt{nH}}$. [Degree-uniform embedding-box bound, equation (5)](../2026-12-12/one-list-of-binary-words-and-its-reversal-at-all-large-order-multipliers.md#a-finite-test-and-its-optimal-asymptotic-rate)

## Testing one extra divisibility in the prescribed fiber

Fix such a fiber $A$ and write $\mu(A)$ for its fair-word mass. Given $U\in A$, sample a fresh word $W$ uniformly in $A$. For $Q\ne P$ of logarithmic measure $h$, the event $Q\mid W-U$ on $A$ is precisely $PQ\mid W-U$. For the simplicity test use $Q=P$, $h=H$ and the event $P^2\mid W-U$. Each conditional probability is bounded by

```math
 \mu(A)^{-1} e^{-n I(H+h)},\qquad
 I(v)=u\,\mathrm{arctanh}(u)-v,\qquad u=\sqrt{1-e^{-2v}}.             \tag{2}
```

Indeed the unconditional probability of the residue of $U$ modulo the indicated product is at most $e^{-nI(H+h)}$. This largest-atom estimate applies to monic unit polynomials with repeated factors and with any ratios among their roots. The function $I$ is strictly increasing, with $I(v)=v+O(v^2)$ at zero. A second bound, for $k=\deg Q\le n$, is $\mu(A)^{-1}2^{-k}$. Fixing the last $n-k$ digits of an unconditional word leaves $2^k$ distinct residues modulo $Q$. [Stable-companion largest-atom estimate and its derivative](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For each $U$ exclude all $Q\ne P$ with $`h_*\le h\le B`$ and $k<n$. The number through degree $D$ is at most $\exp(O_B(D/\ln(2D)))$. For $k\le 8nH$ this is $\exp(o(nH))$. Since $`I(H+h_*)\ge(2-o(1))H`$, their total conditional probability per $U$ is at most $\exp(-(1-o(1))nH)$. Above degree $8nH$ use $2^{-k}$: for large $n$ the census at each such degree is at most $e^{k(\ln2)/4}$. Summing the geometric tail after conditioning costs at most $\exp((1+o(1))nH-6(\ln2)nH+O(1))$. The $P^2$ test costs at most $\exp(-(1-o(1))nH)$ by (2). Factors of degree at least $n$ cannot divide a nonzero pair difference. [Bounded-Mahler-measure polynomial census, equation (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Counting the possible roots on the division line

Suppose $\beta^s=\zeta(\alpha')^r$ for a conjugate $\alpha'$, a root of unity $\zeta$, $s>0$ and $r\ne0$. We can take $\gcd(s,|r|)=1$, since a number with a torsion power is torsion. Write $E=\mathbb Q(\beta)$, $K'=\mathbb Q(\alpha')$. Raising to the order of $\zeta$ and using power stability gives $K'\subset E$, hence $\zeta\in E$. For $e=[E:K']$, relative norm gives

```math
              s[N_{E/K'}\beta]=re[\alpha']
                    \quad\text{in }\mathcal O_{K'}^\times/\mu(K').
```

Primitivity implies $s\mid e$. The absolute logarithmic height is homogeneous under powers and unchanged by torsion, so $\ln M(\beta)=|r|eH/s\ge H$. This proof allows $\beta$ to have distinct conjugates whose quotient is torsion, and allows a power of $\beta$ to be conjugate to $\alpha$. [The relative norm identity](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#simultaneous-power-substitutions-and-units-on-the-same-rational-line)

Only polynomially many such roots can occur at width $n$. A nonzero signed difference has degree below $n$ and Mahler measure at most $\sqrt n$ by Jensen and Parseval. Consequently $s\le e\le n/d$ and $|r|\le \ln n/(2H)$. The order $j$ of $\zeta\in E$ satisfies $\varphi(j)\le n$, so $j\le2n^2$. There are $O(n^4)$ roots of unity of orders within this range. Count at most $n$ choices of $\alpha'$, $O(n\ln n)$ choices of $r$ using $nH\ge1$, and $\sum_{s\le n}s=O(n^2)$ choices of $s$ and a solution of the power equation. Thus $O(n^9)$ roots suffice, with an absolute constant. Below or at measure bound $B$ these are already handled. Above it, the probability of a collision per root per old word is at most $\mu(A)^{-1}e^{-nI(B)}$ by (2).

## Adding words while allowing one equal pair per large factor

Suppose $s$ words have already been selected in $A$. Factor each old pair difference over $\mathbb Q$, and for each nontorsion unit factor $Q\ne P$ of log measure greater than $B$, exclude $Q\mid W-U$ for every old word $U$. There are at most $ns^3$ tests. Two new colliding pairs at the same $Q$ would give an old collision by subtraction. A new collision at a $Q$ that already had an equal pair is itself forbidden. Induction therefore ensures the asserted one-pair bound. Repetition of an old word fails its $P^2$ test.

Together with the previous sections the probability excluded at one step is bounded by

```math
        s\exp(-(1-o(1))nH)
       +O(ns^3+n^9s)\,\mu(A)^{-1}\exp(-n I(B)).                     \tag{3}
```

Here all errors are independent of the previous selections and the chosen words. The second term vanishes uniformly for $s\le e^{nH}$ since $B>0$ is fixed, $H\to0$, and $\ln n=o(nH)$. Choose $\epsilon_n\downarrow0$ slowly enough that the first term tends to zero for $s\le\exp((1-\epsilon_n)nH)$. Greedy selection proves (1).

There is a finite-parameter variant without a fixed upper cutoff $B$. Assume $0<H\le 1/100$ and $d\ln(6n)\le nH/20$. In a largest fiber, each $P^2$ test and each test at $Q\ne P$ of log measure at least $H$ costs at most $e^{-0.91nH}$. Indeed $I(2H)\ge (1-e^{-4H})/2\ge 2H-4H^2$. Protect all external division-line roots individually and impose the one-pair rule on *all* the other factors of log measure at least $H$. There are $O(ns^3+n^9s)$ tests per step. For $s\le e^{nH/5}$ the union bound tends to zero uniformly for large $n$, since $nH\ge20d\ln(6n)$ and $d\ge2$. Thus every sufficiently large width satisfying the two displayed parameter bounds admits at least $\lfloor e^{nH/5}\rfloor$ words with these guarantees.

## Exact gcds and values in the original cyclic group

Let $L(n)$ be the least log Mahler measure of a nontorsion algebraic unit of degree at most $n$ (for $n\ge2$). If $L(n)\to0$, there are unbounded widths with sources of degree $d$ and log measure $H=(1+o(1))L(n)$ such that $d\ln(6n)=o(nH)$. Compressing the classes of conjugates with torsion quotients preserves $H$ and can only lower $d$, and all powers of the compressed unit generate its field. Its class must already be primitive for large $n$. Otherwise extracting a nontrivial root modulo torsion inside that same field gives a unit of degree at most $d$ and measure at most $H/2<L(n)$ in logarithmic units. Take $`h_*=L(n)`$. Every nontorsion unit factor of every nonzero pair difference then meets the threshold. In particular, the monic rational gcd of differences belonging to **any two distinct unordered pairs**, with all cyclotomic and monomial factors removed, is exactly $P$. [Calibration of the degree minimum](../2026-12-12/when-one-extra-bit-determines-the-later-prime-cycle-growth.md#if-the-mahler-minimum-tends-to-zero-at-any-speed) · [Compression and primitivity](counting-common-factors-with-one-prescribed-exponent-gcd.md#normalizing-the-source-and-keeping-every-stride)

Use the resulting list $C$ at a prime $p$ with $n=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and a multiplier $x$ of order at least $\lceil\log_2p\rceil$. Put $`C(x)=\{W(x):W\in C\}\subset\mathbb F_p`$. Then

```math
 \begin{aligned}
    |C(x)|&=1 &&\text{if }P(x)=0,
    \\ |C(x)|&\ge |C|-1 &&\text{if }P(x)\ne0 .
 \end{aligned}                                                        \tag{4}
```

Indeed either every ordinary reading at $x$ is distinct, or the complete partition of the width-$`n`$ binary words lifts to an irreducible nontorsion unit factor $Q$ of a nonzero signed difference, with $Q(x)=0$. Every word difference vanishes at $x$ exactly when $Q$ divides it over $\mathbb Q$. Thus when $P(x)\ne0$ the only possible loss comes from one unordered pair at $Q\ne P$, and there is no loss when $\ln M(Q)\le B$. Conversely $P$ divides every pair difference, giving the first line directly. All these readings take place in the same cyclic group. At the exceptional roots of $P$ the *other* words in the full cube may give many values. The list bound alone leaves their count there open, and $\ln |C|/n$ on this sequence tends to zero. [Exact short-prefix transfer at every prime](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

The loss of one in the algebraic statement is optimal at this size. If a list in a single $P$-fiber is injective at every nontorsion unit outside the conjugates of $\alpha$, fix one reference word. Each nonzero difference from it has the form $\pm T^iP^j$ times a monic cyclotomic product, with $i,j\le n$. There are at most $\exp(O(\sqrt n))$ cyclotomic products through degree $n$, including multiplicities. Thus the list has size at most $\exp(O(\sqrt n))$, uniformly in $P$. On the indicated widths Dobrowolski's estimate $L(n)\gg(\ln\ln n/\ln n)^3$ gives $nH/\sqrt n\to\infty$, so some external unit must witness one lost value. For any fixed $B$ the construction forces every such witness to have log measure greater than $B$. [Cyclotomic product count](how-long-a-second-binary-reading-must-be-to-distinguish-every-message.md#a-change-in-the-size-of-a-single-list-between-one-and-two-readings) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## One list losing at most one value at every multiplier

Dropping the prescribed fiber altogether gives an unconditional bound at **every** sufficiently large width $n$. There is a single list $\mathcal C_n$ of distinct ordinary binary words such that every two differences belonging to distinct unordered pairs have only monomial and cyclotomic factors in their gcd. Consequently at every nontorsion algebraic unit, and at every eligible prime mark on the short-prefix schedule, the list loses **at most one** value. For any fixed $B_0>0$ the list can also be taken injective at every nontorsion unit of log measure at most $B_0$. Quantitatively,

```math
 \ln|\mathcal C_n|\ \ge\ nI(L(n))
       -O_{B_0}\!\left(\frac{nL(n)}{\ln(2+nL(n))}\right).              \tag{5}
```

Here the list is independent of the prime and of its multiplier. This settles the allowed loss at one even along an arbitrarily slowly decreasing degree minimum. A fixed positive lower bound on the rate in (5) still requires a positive lower bound on $L(n)$. [Earlier bounded-loss criterion and forward-list estimate](../2026-12-12/one-list-of-binary-words-and-its-reversal-at-all-large-order-multipliers.md#a-bounded-number-of-lost-values-and-a-uniform-mahler-gap)

Write $v=L(n)$ and $w=nv$. The degree-ten Salem example gives $v\le \ln(6/5)$ for $n\ge10$. Since $I(v)\le v$, $3I(v)\le3\ln(6/5)<\ln2$. Choose a fixed $B\ge B_0$ with $I(B)>3\ln(6/5)$, using $I(B)\to\ln2$ at infinity. The degree lower bound gives $w\gg n(\ln\ln n/\ln n)^3$, in particular $w/\ln(2+w)\gg\ln n$. [Degree-ten example](how-far-apart-the-summands-of-a-salem-collision-can-be.md) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

Given an old word $U$, choose the next word uniformly from the full cube. For every $Q$ with $v\le\ln M(Q)\le B$ of degree at most $\min(n,8w)$ the collision probability is at most $e^{-nI(v)}$. The census bounds the number tested by $\exp(O_B(w/\ln(2+w)))$. Degrees $8w<k<n$ together cost $O(e^{-6(\ln2)w})$ as before, now without conditioning. Excluding the original word itself costs $2^{-n}$. For factors of log measure greater than $B$ use the previous old-edge test, at total cost $ns^3e^{-nI(B)}$ after $s$ words. If $s\le\exp(nI(v)-D_B w/\ln(2+w))$, the sum of all exclusions is less than one for large $n$ and a sufficiently large fixed $D_B$. Greedy continuation proves (5). No nontorsion irreducible can divide two different pair differences. This is the stated finite gcd test, which transfers to the original cyclic inputs by the complete-partition lifting argument in (4).

One ordinary derivative gcd suffices for the finite test. For each unordered pair $e$ take the squarefree part of its nonzero difference, monic normalized and stripped of monomial and cyclotomic factors. Form the product $R$ of these parts, counting each pair separately. Then the test is precisely $\gcd(R,R')=1$. The exponent of an irreducible in $R$ counts equal pairs at that source, even if its root is multiple in an individual difference. For the prescribed-fiber list at the calibrated threshold $`h_*=L(n)`$, divide one $P$ from each stripped squarefree difference before taking the product, and check simplicity at $P$ directly on each original difference. For a larger threshold first discard factors of log measure below that threshold, since the one-pair conclusion only controls the retained factors.

Requiring zero lost values admits only $\exp(O(\sqrt n))$ words by the same cyclotomic product count, now without the factor $P$. This bound applies even if one tests only the eligible prime marks at their prescribed width, since every colliding native partition is realized by an eligible mark in every sufficiently large dyad with that prefix width. Conversely, on any unbounded sequence of widths a list of at least $e^{cn}$ words passing the two-edge gcd test would give $\ln M(\beta)\ge c$ for every fixed nontorsion algebraic unit $\beta$. Evaluate at $\beta$ to get $e^{cn}-1$ distinct ordinary values and apply the embedding box with its fixed degree. Thus **one allowed loss**, tested just by ordinary polynomial gcds, already gives an equivalent fixed-positive-rate criterion. [Realization of every native partition in the original prime dyad](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#one-prescribed-partition-at-the-actual-width)

## A four-word check

Let $P=T^4-T^3-T^2-T+1$ and take its real root $\alpha>1$. Writing $v=T+T^{-1}$ gives $P/T^2=v^2-v-3$. One real conjugate of $v$ lies in $(-2,2)$, so $v^2-4$ cannot be a square in its real quadratic field. Thus $P$ is irreducible. The other conjugate of $v$ exceeds two, giving exactly one root of $P$ outside the circle. Every power of $\alpha$ generates the quartic field, since all embeddings above $\alpha^k$ have modulus greater than one at $\alpha$. This example illustrates the pair-gcd and division-line conclusions directly.

Put $t=T^5$, $D=T+T^2+T^3$, and choose $A_i$ from $0,1,t,1+t+t^3$. The four words $W_i=D(1+t+t^3)+PA_i$ are binary of width 20 because each affected block replaces $D$ by $1+T^4$. Only the pair with $A_i=0$ and $A_j=1+t+t^3$ has a noncyclotomic cofactor after division by $P$. If $\beta$ is a root of that cofactor then $\beta^5$ is a root of the irreducible cubic $Y^3+Y+1$. Such a $\beta$ cannot lie on the division line of any conjugate of $\alpha$: raising the defining equation to $`5\mathop{\mathrm{ord}}(\zeta)`$ would place a field of degree four inside $\mathbb Q(\beta^5)$ of degree three. The other differences in the $A_i$ are monomials or products of monomials and cyclotomics. The following PARI/GP check exhausts all six differences and all fifteen gcds.

```gp
P=x^4-x^3-x^2-x+1;
t=x^5; D=x+x^2+x^3; A=[0,1,t,1+t+t^3];
W=vector(4,i,D*(1+t+t^3)+P*A[i]);
check(b)=if(!b,error("failed check"));
noncyc(f)={my(v=factor(f),g=1);for(i=1,matsize(v)[1],my(q=v[i,1]);if(poldegree(q)>0 && q!=x && !poliscyclo(q),g*=q^v[i,2]));g};
for(i=1,4,check(poldegree(W[i])<20);for(j=0,19,check(setsearch([0,1],polcoef(W[i],j))>0)));
E=List();for(i=1,4,for(j=i+1,4,listput(E,W[j]-W[i])));
for(i=1,6,check(E[i]%P==0 && (E[i]/P)%P!=0);for(j=1,i-1,check(noncyc(gcd(E[i],E[j]))==P)));
for(i=1,6,check(noncyc(E[i]/P)==if(i==3,1+t+t^3,1)));
check(polisirreducible(x^3+x+1));
```

At width four the maximum list with zero lost values has size 8, attained only by the words of even Hamming weight. Allowing one lost value raises the maximum to 11, with 48 maximizers. For example, numbering a word by its value at $T=2$, one such list is $0,1,2,3,4,5,7,8,11,13,14$. To reproduce the maxima, group the forbidden pairs and unions of two pairs into binary masks. A list is legal exactly when its mask contains none of the corresponding forbidden masks. The code continues the preceding block and exhausts all $2^{16}$ lists.

```gp
W4=vector(16,j,sum(k=0,3,bittest(j-1,k)*x^k));
E4=List();F4=List();
for(j=1,16,for(i=1,j-1,my(g=noncyc(W4[j]-W4[i]));if(g!=1,listput(E4,2^(i-1)+2^(j-1));listput(F4,g))));
G4=List();for(i=1,#E4,for(j=1,i-1,if(poldegree(gcd(F4[i],F4[j]))>0,listput(G4,bitor(E4[i],E4[j])))));
bad=[Set(Vec(E4)),Set(Vec(G4))];top=[0,0];num=[0,0];
legal(m,j)=!sum(i=1,#bad[j],bitand(m,bad[j][i])==bad[j][i]);
for(m=0,65535,my(k=hammingweight(m));for(j=1,2,if(k>=top[j] && legal(m,j),if(k>top[j],top[j]=k;num[j]=0);num[j]++)));
check(top==[8,11] && num==[1,48]);
check(legal(sum(i=0,15,(hammingweight(i)%2==0)*2^i),1));
check(legal(vecsum(apply(i->2^i,[0,1,2,3,4,5,7,8,11,13,14])),2));
```
