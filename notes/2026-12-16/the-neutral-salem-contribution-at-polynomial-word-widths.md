# The neutral Salem contribution at polynomial word widths

Let $1<\beta\le26/25$ be a Salem number of degree $d$, let $P$ be its minimal polynomial and let $S_n(z)$ be the set of ordinary subset sums of $1,z,\ldots,z^{n-1}$. For every $0<\epsilon<1$ there are constants $D_\epsilon,A_\epsilon$ depending only on $\epsilon$ such that for $d\ge D_\epsilon$ and $n\ge d^{A_\epsilon}$,
~~~math
        \ln|S_n(\beta)|\ge n\ln\beta+(1-\epsilon)(d-2)\ln n .         \tag{1}
~~~
At **every** prime $p$ and scalar root $x$ of $P\bmod p$ the same bound holds at $n=\lceil\log_2p\rceil$ in this range. Consequently for $d\to\infty$ and $\ln n/\ln d\to\infty$ the actual neutral correction at natural width satisfies
~~~math
           \ln|S_n(x)|-n\ln\beta=(1+o(1))(d-2)\ln n.                 \tag{2}
~~~
In fact there are absolute constants $C_0,C_1$ such that for all sufficiently large $d$ and $n\ge d^{C_0}$ the left side of (1) is at least
~~~math
       n\ln\beta+(d-2)\ln n-C_1 d\sqrt{(\ln d)(\ln n)} .               \tag{4}
~~~
The earlier estimate for the full neutral exponent carries an additive loss $O(d^2\ln(2d))$. It gives (2) when $d\ln(2d)=o(\ln n)$. The proof here permits the omission of a small proportion of conjugates and selects the positions used for the real coordinate separately in each block. [Full-exponent bound and the matching elementary upper estimate](a-degree-uniform-neutral-root-factor-in-ordinary-salem-subset-sums.md)

## Keeping almost every conjugate at polynomial separation

Write the neutral roots in conjugate pairs. Their eighth powers and the eighth powers of the real roots are all distinct. A torsion quotient of two different conjugates is impossible, by sending one to $\beta$ and using uniqueness of the exterior root. The powered polynomial is monic integral and separable with measure $\beta^8$. The absolute value of its Vandermonde determinant is therefore at least one.

Fix $0<\delta<1$. For a large constant $a=a(\delta)>1$, take a maximal matching among the powered neutral roots, joining pairs of distance less than $\Delta=d^{-a}$. If there are $k$ disjoint pairs, subtract one row of each pair from the other in the Vandermonde matrix. Each difference row has Euclidean norm at most $d^{3/2}\Delta$ by telescoping the powers on the circle. Hadamard gives
~~~math
            1\le d^{d/2}(d\Delta)^k\beta^{8(d-1)}.
~~~
Thus $k\le (1/2+O(1/\ln d))d/(a-1)$. Remove the matched endpoints and their complex conjugates. At most $4k$ roots are removed, and maximality gives mutual separation at least $\Delta$ among all the remaining powered neutral roots. Choose $a$ so that the number $2s$ of retained roots satisfies $2s\ge(1-\delta)(d-2)$ at large $d$. Write $z_1,\ldots,z_s$ for one original root from each retained pair.

## Keeping the real coordinate in an interval

Put $\rho=\beta^8$ and let $M=8m$ be the least positive multiple of eight with $\beta^M\ge101$. Then $101\le\beta^M<101\beta^8$, and $m\ll(\ln(3d))^3$ follows from the effective height bound for a Salem number of degree $d$. Put $A=\beta^M-1$ and $B=\beta^7 A$. They are bounded above and below by absolute positive constants. We use
~~~math
              (\rho-1)B+8\beta^7\le A .
~~~
Indeed $\beta^7(\beta^8-1)<1/2$ and $8\beta^7<12$ on the specified interval, while $A\ge100$. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

Take $N=\lfloor(n-M)/8\rfloor$. Each step $0\le i<N$ uses opposite signs on positions $8i+h_i$ and $8i+h_i+M$, with the later sign denoted by $a_i$. The lane $h_i$ is selected from $\{0,1,2,3\}$ when $\lfloor i/m\rfloor$ is even and from $\{4,5,6,7\}$ otherwise. In particular $h_{i-m}\ne h_i$ wherever both are defined, so the paired sites are disjoint. Every remaining position $8i+h$ with $0\le i<N$, $0\le h<8$, is assigned a free sign. These are exactly the lanes other than $h_i$ and, when $i\ge m$, $h_{i-m}$. All used positions are below $n$.

Read steps from large $i$ down to zero. With arbitrary signs in the free lanes, their real increment $u_i$ has $|u_i|\le8\beta^7$. The real recurrence is
~~~math
            y'=\rho y+u_i+\beta^{h_i}A a_i .
~~~
For $|y|\le B$ one can choose $a_i\in\{-1,1\}$ to make $|y'|\le B$. In fact $A\le\beta^{h_i}A\le B$ and $|\rho y+u_i|\le B+A$. This frees the other lanes to steer the neutral coordinates.

## Choosing the two lanes of least cost

Use the real Euclidean norm and inner product on $\mathbb C^s$. Write $v_h=(z_\ell^h)_{\ell\le s}$ and $R=\mathrm{diag}(z_\ell^8)$. Fix an integer $L\ge C(s/\Delta+ms+1)$ with a sufficiently large absolute $C$, choosing the least such integer. In a block of $L$ steps, for a unit vector $w$ put
~~~math
 f_h(j)=\langle w,R^jv_h\rangle,\quad
 F_h=\sum_{j=0}^{L-1}|f_h(j)|,\quad F=\sum_{h=0}^7 F_h .
~~~
Each projection is real and bounded by $\sqrt s$. It is a sum of exponentials on the $2s$ separated frequencies $z_\ell^{\pm8}$ with sum of squared coefficient magnitudes $1/2$ and sum of coefficient magnitudes at most $\sqrt s$. The geometric-series bound for the cross terms gives $\sum_{j<L}|f_h(j)|^2\ge L/2-2s/\Delta\ge L/4$. Hence $F_h\ge L/(4\sqrt s)$.

Partition the steps into blocks of length $L$ starting from the low-index end and a possible shorter remainder at the high-index end. Fix the default lanes $0,4$, one in each palette. On the first and last $m$ steps of each block use the default lane of the prescribed palette, and use defaults on the whole shorter remainder. On the rest of a full block choose the lane minimizing $F_h$ in each palette, denoting them by $b_0,b_1$. Their total cost $F_* = F_{b_0}+F_{b_1}$ is at most $F/4$. Where a partner comes from the adjacent block its lane is already prescribed by the boundary defaults. All free lanes in the block are therefore known when choosing its signs, including in descending order. In addition the set of used positions above $8N-1$ is fixed since the last $m$ lane choices are defaults.

After iterating the recurrence over a block, the exponent $j$ multiplying an increment runs once through $0,\ldots,L-1$. Set each free sign to give its most negative projection onto $w$. Except on $O(m)$ steps the two unavailable lanes are precisely $b_0,b_1$. Thus the free signs give projection at most $-(F-F_*)+O(m\sqrt s)$. The projection of the real-control pair at its step is $a_i(f_{h_i}(j+m)-f_{h_i}(j))$. For its total absolute cost there is the bound
~~~math
             \sum_{\rm block}|f_{h_i}(j+m)-f_{h_i}(j)|
                         \le 2F_*+O(m\sqrt s).
~~~
Off the boundary, sum the absolute values for each of the two chosen lanes over the entire block. Shifting its index interval by $m$ costs at most $m\sqrt s$ per lane. The boundary uses only $O(m)$ further terms. This bound holds for every choice of $a_i$ required by the real recurrence. The total projection is therefore at most $-F+3F_*+O(m\sqrt s)\le-cL/\sqrt s$, with an absolute $c>0$, using $L\ge Cms$. The norm of the block increment is at most $K=10L\sqrt s$.

## Reaching targets with ordinary bits

For a neutral starting state $Z$ choose $w=R^L Z/\|Z\|$ at the start of the block, with an arbitrary unit choice at zero. Put $v=cL/\sqrt s$, decreasing $c$ if necessary. The estimate just proved bounds the squared final norm by $\|Z\|^2-2v\|Z\|+K^2$. Above $T=2K^2/v+2v$ the norm decreases by at least $v/2$. The ball of radius $T+K$ is invariant at block ends, by this decrease above $T$ and the triangle inequality below it. The initial short remainder changes the norm by at most $K$. If $N\ge C'Ls$ then all starting states of norm at most $c'N/\sqrt s$ end within radius $T+K$, by choosing $c'>0$ sufficiently small relative to $c$ and summing the available block decreases.

Given any real target $|\theta|\le B\rho^N$ and neutral target $\|\xi\|\le c'N/\sqrt s$, start at $y=-\rho^{-N}\theta$, $Z=-R^{-N}\xi$. The resulting signed sum approximates both targets, with real error at most $B$ and neutral error at most $T+K=O(Ls^{3/2})$. All the signed words use the same set of positions. Indeed they use every position below $8N$ and the fixed partner sites above it. Replacing signs by bits thus applies one fixed translation and division by two. The unoccupied positions can be assigned zero. By comparing the volume of the target cylinder to the volume of one error cylinder, the number of distinct ordinary endpoints is at least
~~~math
              \rho^N \left(\frac{c''N}{Ls^2}\right)^{2s}.               \tag{3}
~~~
The Euclidean unit ball volume cancels in this ratio. Since $N=\lfloor(n-M)/8\rfloor$ and $\beta^M$ is absolutely bounded, $\rho^N\gg\beta^n$. Also $Ls^2\ll_\delta d^{a+4}$ and $N\asymp n$ throughout the claimed range. Choose $\delta=\epsilon/4$, then choose $A_\epsilon$ sufficiently large that $N\ge C'Ls$ and $\ln(c''N/(Ls^2))\ge(1-\epsilon/4)\ln n$ for all $n\ge d^{A_\epsilon}$ and sufficiently large $d$. The slack absorbs the constant in $\rho^N\gg\beta^n$. This proves (1).

## Every scalar prime reduction at its natural width

For the uniform error in (4), write $u=(\ln n)/\ln d$ and choose $a=1+\sqrt u$. The matching estimate omits at most $O(d/\sqrt u)$ roots with an absolute constant. The choice of $L$ gives $Ls^2\ll d^{a+3}$ uniformly in $a\ge2$ at large $d$. Thus for $u$ larger than an absolute constant, $N\gg Ls$ and $\ln(c''N/(Ls^2))\ge\ln n-O(\sqrt{(\ln d)(\ln n)})$. In (3) the omitted dimensions and the width lost in each retained dimension each cost $O(d\sqrt{(\ln d)(\ln n)})$, proving (4).

If distinct native endpoints have equal reductions, their nonzero difference is $W(\beta)$ for a polynomial with coefficients in $\{-1,0,1\}$, degree below $n$, and $p$ divides its norm. This follows by reducing the resultant with $P$. The expanding, contracting and neutral coordinates give
~~~math
 |N_{\mathbb Q(\beta)/\mathbb Q}W(\beta)|
       \le \frac{\beta^n n^{d-2}}{(\beta-1)(1-\beta^{-1})}.
~~~
For $n=\lceil\log_2p\rceil$ and $n\ge d^{A_\epsilon}$ with $A_\epsilon\ge2$, the logarithm of the right side is at most $n\ln(26/25)+o(n)$ uniformly, using $d\ln n=o(n)$ and Voutier's bound on $(\beta-1)^{-1}$. This is less than $\ln p>(n-1)\ln2$ at sufficiently large $d$, proving exact transfer. For the upper bound in (2) one may use the elementary box count $|S_n(\beta)|\le e^{O(d)}\beta^n n^{d-2}$ from the linked full-exponent estimate. Taking fixed $\epsilon$ arbitrarily small now proves (2). The resulting contribution is sublinear in $n$ when $\ln n/\ln d\to\infty$. A uniform positive lower bound for the leading rate $\ln\beta$ as the degree varies remains open.
