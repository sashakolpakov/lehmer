# Forbidding pairs of positions at a return

## A graph that can depend on the multiplier

At an $n$-bit prime $p$ take $x$ of order at least $n$ and $m=\lfloor n/2\rfloor$. Form two uniform independent ordered lists of $h$ positions in $[0,m)$, allowing repetitions, and condition on equality of the two sums of powers of $x$. Use signs $+$ and $-$ to distinguish the two lists. Call this the return experiment.

A graph $G$ has $2m$ vertices $(i,\pm)$. It is undirected, allows loops and is invariant under reversing all signs. The sampled slots avoid $G$ if no **two different slots** give an edge. A loop means that sampling its vertex twice is forbidden. Write

* $P_R(G)$ for the avoidance probability in the return experiment,
* $P_0(G)$ for the avoidance probability on $k=2h$ independent uniform vertices, with signs chosen independently as well.

If the rule ignores signs, $P_0$ is just the ordinary probability for two independent lists. Let $D$ be the maximum number of forbidden neighbours of a vertex, with a loop counted once.

**Theorem.** There is an absolute $\eta>0$ with the following property. Uniform exponential growth of ordinary subset sums is equivalent to the existence of absolute $c,\delta>0$ such that for all sufficiently large eligible inputs and **each** $1\le h\le\delta m$ there is a graph with

~~~math
       \boxed{\displaystyle
        D\le\eta m/h,\qquad P_R(G)\le e^{-ch}P_0(G).}                  \tag{1}
~~~

The graph can be chosen after seeing $p,x,h$. In particular one may design the forbidden pairs using the arithmetic of the powers. This freedom follows from a uniform lower comparison, proved below for arbitrary finite abelian groups.

Here is a consequence if growth fails. Use the [sequence where the overlap is smallest](the-least-overlap-and-the-upper-tail-for-two-lists-with-equal-sums.md#the-extremum-and-the-distribution-forced-by-failure), with $S$ the log number of ordinary sums on the full $n$ sites. For every $h\sim S/4$, simultaneously for all the graphs with $1\le D\le\eta m/h$,

~~~math
       \boxed{\displaystyle
             \ln\frac{P_R(G)}{P_0(G)}\ge-o(h^2D/m).}                   \tag{2}
~~~

The scale $h^2D/m$ can be of order $h$. For example take $b$ nearly equal blocks with $2h/b\to\rho$ for sufficiently small fixed $\rho>0$. Forbid two slots anywhere in the same block, including repeated positions and either sign. Then for every such partition

~~~math
         \frac1{2h}\ln P_R(G)\ge
             -1-\frac{1-\rho}{\rho}\ln(1-\rho)-o(1).                  \tag{3}
~~~

Indeed the probability of using distinct blocks under independent sampling is $(b)_{2h}/b^{2h}$ up to a factor $e^{o(h)}$, with the falling factorial here. Each block size is within one of $m/b\to\infty$, and $D\le2\lceil m/b\rceil$. Stirling and (2) give (3). Thus the comparison still has content for events that are exponentially rare before conditioning.

## A finite estimate from the next return

Let $g_0,\ldots,g_{m-1}$ be any list in a finite abelian group. Let $M_j$ be the probability of equality of sums for two independent lists of $j$ positions. Put

~~~math
          N=2m,\qquad k=2h,\qquad
          \omega=k^2D/N,\qquad
          \Delta=1-\frac{k+1}{k+2}\frac{M_{h+1}}{M_h}.
~~~

There are absolute $C,\eta>0$ such that if $M_h\ge e^{-4h}$ and $kD/N\le\eta$, then

~~~math
    \boxed{\displaystyle
       \frac{P_R(G)}{P_0(G)}
               \ge \exp(-C\omega\Delta)-e^{-k}.}                      \tag{4}
~~~

If $D=0$ all probabilities are one. Otherwise the bound on $kD/N$ guarantees $P_0(G)>0$. The proof also gives an upper bound using the same graph expansion.

Choose a uniform character $\chi$ and independent uniform angle $\phi$, and set $z_{i,+}=e^{\mathrm i\phi}\chi(g_i)$ and $z_{i,-}=\bar z_{i,+}$. Put $X=N^{-1}\sum_v z_v$ and $V=|X|$. Write $a_j(z)$ for $1/j!$ times the sum of products $z_{v_1}\cdots z_{v_j}$ over all ordered $j$-tuples of vertices avoiding $G$. In particular $a_0=1$. Averaging the common angle restricts to balanced signs, and averaging the character imposes the return. Avoidance is unchanged by reordering slots. Consequently

~~~math
    \frac{P_R(G)}{P_0(G)}
          =\frac{\mathbb E a_k(z)}{a_k(\mathbf 1)\mathbb E V^k},
       \qquad
     \mathbb E V^k=2^{-k}\binom{k}{h} M_h .                           \tag{5}
~~~

Under the weight $V^k/\mathbb E V^k$ the mean of $1-V^2$ is exactly $\Delta$ by (5) at $k$ and $k+2$.

## Controlling the connected terms

Multiply every $z_v$ by $-1$ if necessary to make the sum $NV$. This preserves $a_k$. All coefficients are real by the symmetry of the graph. Define $c_r(z)$ by

~~~math
           \ln\sum_{j\ge0} a_j(z)t^j=\sum_{r\ge1} c_r(z)t^r .
~~~

We have $c_1(z)=NV$, and for $r\ge2$ with an absolute $C_1$,

~~~math
 \begin{aligned}
      |c_r(z)| &\le C_1^r N D^{r-1},
      \\ |c_r(z)-c_r(\mathbf 1)| &\le
                          C_1^r N D^{r-1}(1-V).
 \end{aligned}                                                       \tag{6}
~~~

To see this, for a given list of $r$ vertices draw the graph on the $r$ slot labels, joining pairs that give a forbidden edge. Expanding the avoidance indicator gives a sum over subgraphs with sign $`(-1)^{\#\text{edges}}`$. Grouping by connected components exponentiates the series for connected subgraphs, since vertex assignments and signs factor over components. Thus $c_r$ uses just the connected spanning subgraphs with their signs and the factor $1/r!$.

The absolute value of this signed sum for any given slot graph is at most its number of spanning trees. Order all edges and group connected subgraphs by their greedy spanning tree, adding edges in order when they join different components. For a fixed tree the other edges allowed are exactly those later than every edge on their tree path. They may be included independently, so the signed sum has magnitude zero or one in each group.

There are at most $r^{r-1}$ labelled trees by recording parents with a fixed root. For each tree there are at most $ND^{r-1}$ assignments by choosing the root first. This gives the first bound of (6) by $r!\ge(r/e)^r$. For the second, take real parts and use

~~~math
             1-\Re\prod_{j=1}^r z_{v_j}
                     \le r\sum_{j=1}^r(1-\Re z_{v_j}).
~~~

This follows from the triangle inequality on the circle and Cauchy–Schwarz. Root the tree at the slot in each summand and sum over its values, giving $N(1-V)$ in place of $N$. The extra $r^2$ is absorbed in $C_1^r$.

## Recovering the coefficient for the specified length

Fix a small absolute $v_0>0$ to be chosen below. On $V\ge v_0$ and for sufficiently small $\eta$ depending only on $v_0$ we claim

~~~math
        \boxed{\displaystyle
           \left|\ln\frac{a_k(z)}{V^k a_k(\mathbf1)}\right|
                         \le C\omega(1-V),\qquad a_k(z)>0.}            \tag{7}
~~~

Put $d_j(z)=j a_j(z)/(NV a_{j-1}(z))$. As in the [single-site calculation (7)](how-rare-are-disjoint-lists-in-an-equal-sum.md#coefficients-away-from-a-small-mean),

~~~math
        d_j(z)=1+\sum_{r=2}^j\frac{r c_r(z)}{(NV)^r}
                          \prod_{s=1}^{r-1}\frac{j-s}{d_{j-s}(z)}.
~~~

Starting with $d_1=1$, if all earlier ratios are at least $1/2$ the absolute terms are bounded by $(C_2 jD/N)^{r-1}$ by (6), with constants now allowed to depend on $v_0$. Thus the ratios stay within $1/2$ of one and are positive by induction. The same holds at $\mathbf1$.

Let $E_{j-1}$ be the maximum of $|d_i(z)-d_i(\mathbf1)|$ through $i=j-1$. Subtract the two recursions. In the term for $r$, (6) and $|V^{-r}-1|\le r v_0^{-r-1}(1-V)$ control the coefficient change. Telescoping the product of the reciprocals costs at most $(r-1)2^r E_{j-1}$ before the factors $j-s$. Summing geometric series gives

~~~math
           |d_j(z)-d_j(\mathbf1)|
              \le C_3(jD/N)(1-V+E_{j-1}).
~~~

Choose $C_3\eta\le1/2$. Then $E_{j-1}\le 1-V$ by induction. Summing log differences gives (7).

For $V<v_0$ use the coefficient circle of radius $Kk/N$ with $K$ a large absolute constant. By (6) and $C_1 K\eta\le1/2$ the log series converges there. We get

~~~math
       |a_k(z)|\le (N/(Kk))^k\exp(Kkv_0+C_4 K^2\eta k).
~~~

On the other hand $a_k(\mathbf1)\ge (N^k/k!)e^{-2\eta k}$ by choosing slots in order, since at most $jD$ vertices are excluded after $j$ choices. Also $\mathbb E V^k\ge e^{-2k}/(k+1)$ by assumption. First choose $K$ large, then $v_0$ small and finally $\eta$ small enough that

~~~math
       \frac{|a_k(z)|}{a_k(\mathbf1)\mathbb E V^k}
                +\frac{V^k}{\mathbb E V^k}\le e^{-k}
                         \qquad(V\lt v_0).
~~~

These choices also allow all the preceding smallness requirements on $\eta$. Write $\mathbb E_k$ for the $V^k$ weight. Equations (5) and (7) now give

~~~math
     \mathbb E_k e^{-C\omega(1-V)}-e^{-k}
        \le \frac{P_R(G)}{P_0(G)}
        \le \mathbb E_k e^{C\omega(1-V)}+e^{-k}.                      \tag{8}
~~~

Jensen and $1-V\le1-V^2$ prove (4).

## Consequences for geometric progressions

If uniform growth fails, on the stated sequence $M_h=e^{-2h+o(h)}$ and $M_{h+1}/M_h\to1$ by the [walk limits (4)](the-least-overlap-and-the-upper-tail-for-two-lists-with-equal-sums.md#finding-the-minimizing-length). Thus $\Delta=o(1)$ and $h^2/m\to\infty$. This proves (2) by (4) since $\omega\le\eta k$. In particular no graph satisfies (1) for any fixed $c>0$ along this sequence.

Conversely if uniform growth holds, forbid just $(i,+)$ together with $(i,-)$ at every position. This has $D=1$ and $P_R(G)\le e^{-c'h}$ throughout the [sparse disjointness test (1)](how-rare-are-disjoint-lists-in-an-equal-sum.md#a-test-on-the-entire-sparse-range). The direct sequential bound gives $P_0(G)\ge\exp(-2 k^2/N)$ for $k/N\le1/2$. Decreasing $\delta$ to be at most $\eta$ and sufficiently small in terms of $c'$ gives (1) with $c=c'/2$.

A two-sided version holds if $2h/(mH)\to\lambda>1$ fixed on the same sequence, where $H\sim S/n$ is the log measure of the lifting unit. For some $\eta_\lambda>0$, uniformly for $1\le D\le\eta_\lambda m/h$,

~~~math
                   \ln(P_R(G)/P_0(G))=o(h^2D/m).                    \tag{9}
~~~

Indeed $M_h=\exp(-mH+o(k))$ by the same walk formula and $\Delta\to0$. The [critical exponential estimate](the-two-endpoints-of-a-positive-cayley-return.md#a-balanced-exponential-integral) gives $\ln\mathbb E e^{mH V}=o(k)$ using symmetry of $X$ and dropping the angle by Fourier positivity. For large inputs,
$k-mH-C\omega\ge c_\lambda k$ after decreasing $\eta_\lambda$. For fixed $\epsilon>0$ the part of $\mathbb E_k e^{C\omega(1-V)}$ where $1-V\ge\epsilon$ is at most

~~~math
       \frac{e^{-mH-c_\lambda k\epsilon}}{\mathbb E V^k}
                        \mathbb E e^{mHV}
                         =e^{-c_\lambda k\epsilon+o(k)}
~~~

by $\ln V\le V-1$. The remaining part costs at most $e^{C\omega\epsilon}$. Since $\omega\to\infty$, (8) and then $\epsilon\downarrow0$ prove (9).

The graph inequality (1) remains open. Its lower comparison allows nonuniform exclusions and partitions chosen for each input, including at the exact factorial crossing.
