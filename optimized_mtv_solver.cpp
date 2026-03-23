#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <queue>
#include <string>
#include <utility>
#include <vector>

using namespace std;

namespace {

constexpr double EPS = 1e-9;
constexpr double INF = 1e100;
constexpr double ZERO_EPS = 5e-13;

struct Vec {
    double x, y;

    Vec(double x_ = 0.0, double y_ = 0.0) : x(x_), y(y_) {}

    Vec operator+(const Vec& o) const { return {x + o.x, y + o.y}; }
    Vec operator-(const Vec& o) const { return {x - o.x, y - o.y}; }
    Vec operator*(double k) const { return {x * k, y * k}; }
    Vec operator/(double k) const { return {x / k, y / k}; }
};

inline double dot(const Vec& a, const Vec& b) { return a.x * b.x + a.y * b.y; }
inline double cross2(const Vec& a, const Vec& b) { return a.x * b.y - a.y * b.x; }
inline double cross(const Vec& a, const Vec& b, const Vec& c) { return cross2(b - a, c - a); }
inline double norm2(const Vec& a) { return dot(a, a); }
inline double length(const Vec& a) { return sqrt(norm2(a)); }
inline int sgn(double x) { return (x > EPS) - (x < -EPS); }
inline Vec neg(const Vec& v) { return {-v.x, -v.y}; }

struct AABB {
    double minx, miny, maxx, maxy;

    AABB() : minx(INF), miny(INF), maxx(-INF), maxy(-INF) {}

    void add(const Vec& p) {
        minx = min(minx, p.x);
        miny = min(miny, p.y);
        maxx = max(maxx, p.x);
        maxy = max(maxy, p.y);
    }

    void addBox(const AABB& b) {
        minx = min(minx, b.minx);
        miny = min(miny, b.miny);
        maxx = max(maxx, b.maxx);
        maxy = max(maxy, b.maxy);
    }

    bool overlaps(const AABB& o) const {
        return !(maxx < o.minx - EPS || o.maxx < minx - EPS || maxy < o.miny - EPS || o.maxy < miny - EPS);
    }

    AABB shifted(const Vec& t) const {
        return {minx + t.x, miny + t.y, maxx + t.x, maxy + t.y};
    }

private:
    AABB(double ax, double ay, double bx, double by) : minx(ax), miny(ay), maxx(bx), maxy(by) {}
};

inline AABB make_box(const Vec& a, const Vec& b) {
    AABB box;
    box.add(a);
    box.add(b);
    return box;
}

inline double point_aabb_dist2(const Vec& p, const AABB& b) {
    double dx = 0.0;
    double dy = 0.0;
    if (p.x < b.minx) dx = b.minx - p.x;
    else if (p.x > b.maxx) dx = p.x - b.maxx;
    if (p.y < b.miny) dy = b.miny - p.y;
    else if (p.y > b.maxy) dy = p.y - b.maxy;
    return dx * dx + dy * dy;
}

inline double box_area(const AABB& b) {
    return max(0.0, b.maxx - b.minx) * max(0.0, b.maxy - b.miny);
}

struct Polygon {
    vector<Vec> p;
    AABB box;
    Vec center;
    bool is_convex = false;

    void build() {
        box = AABB();
        center = Vec();
        for (const Vec& pt : p) {
            box.add(pt);
            center = center + pt;
        }
        center = center / static_cast<double>(p.size());

        is_convex = true;
        const int n = static_cast<int>(p.size());
        int sign = 0;
        for (int i = 0; i < n; ++i) {
            const int s = sgn(cross(p[i], p[(i + 1) % n], p[(i + 2) % n]));
            if (s == 0) continue;
            if (sign == 0) sign = s;
            else if (sign != s) {
                is_convex = false;
                break;
            }
        }
    }
};

struct SegItem {
    Vec a, b;
    AABB box;
    int idx;
};

struct BVHNode {
    AABB box;
    int l = -1;
    int r = -1;
    int start = 0;
    int end = 0;
};

struct AxisInfo {
    Vec axis;
    double aMin, aMax;
    double bMin0, bMax0;
};

struct HeapNode {
    double key;
    int nodeId;
    bool operator<(const HeapNode& o) const { return key > o.key; }
};

class Solver {
public:
    void readInput() {
        cin >> n1 >> n2;
        if (!cin || n1 < 3 || n2 < 3) return;
        A.p.resize(n1);
        B.p.resize(n2);
        for (int i = 0; i < n1; ++i) cin >> A.p[i].x >> A.p[i].y;
        for (int i = 0; i < n2; ++i) cin >> B.p[i].x >> B.p[i].y;
    }

    bool valid() const { return cin && n1 >= 3 && n2 >= 3; }

    void preprocess() {
        A.build();
        B.build();
        buildEdges(A, AEdges);
        buildEdges(B, BEdges);
        buildBVH(AEdges, aEdgeOrder, aEdgeTree);
        buildBVH(BEdges, bEdgeOrder, bEdgeTree);
        buildConfigurationSegments();
        buildBVH(cfgSegs, cfgOrder, cfgTree);
        if (A.is_convex && B.is_convex) buildSatAxes();
        else satAxes.clear();
    }

    Vec solve(const Vec& shift) {
        if (!A.box.overlaps(B.box.shifted(shift))) return {};
        if (!interiorsOverlapShifted(shift, neg(shift))) return {};
        return (A.is_convex && B.is_convex) ? convexMtvFast(shift) : nonconvexExactBvh(shift);
    }

private:
    int n1 = 0, n2 = 0;
    Polygon A, B;
    vector<SegItem> cfgSegs;
    vector<SegItem> AEdges;
    vector<SegItem> BEdges;
    vector<int> cfgOrder;
    vector<int> aEdgeOrder;
    vector<int> bEdgeOrder;
    vector<BVHNode> cfgTree;
    vector<BVHNode> aEdgeTree;
    vector<BVHNode> bEdgeTree;
    vector<AxisInfo> satAxes;

    static bool onSegment(const Vec& a, const Vec& b, const Vec& p) {
        return sgn(cross(a, b, p)) == 0 && dot(p - a, p - b) <= EPS;
    }

    static bool bboxIntersect(const Vec& a, const Vec& b, const Vec& c, const Vec& d) {
        return !(max(a.x, b.x) < min(c.x, d.x) - EPS || max(c.x, d.x) < min(a.x, b.x) - EPS ||
                 max(a.y, b.y) < min(c.y, d.y) - EPS || max(c.y, d.y) < min(a.y, b.y) - EPS);
    }

    static bool segProperIntersect(const Vec& a, const Vec& b, const Vec& c, const Vec& d) {
        if (!bboxIntersect(a, b, c, d)) return false;
        const double c1 = cross(a, b, c);
        const double c2 = cross(a, b, d);
        const double c3 = cross(c, d, a);
        const double c4 = cross(c, d, b);
        return sgn(c1) * sgn(c2) < 0 && sgn(c3) * sgn(c4) < 0;
    }

    static Vec closestPointOnSegment(const Vec& p, const Vec& a, const Vec& b) {
        const Vec ab = b - a;
        const double l2 = norm2(ab);
        if (l2 <= EPS) return a;
        double t = dot(p - a, ab) / l2;
        t = max(0.0, min(1.0, t));
        return a + ab * t;
    }

    static Vec unitLeftNormal(const Vec& a, const Vec& b) {
        const Vec e = b - a;
        const double l = length(e);
        if (l <= EPS) return {};
        return {-e.y / l, e.x / l};
    }

    static pair<double, double> projectPolygonBase(const Polygon& poly, const Vec& axis) {
        double mn = dot(poly.p[0], axis);
        double mx = mn;
        for (size_t i = 1; i < poly.p.size(); ++i) {
            const double v = dot(poly.p[i], axis);
            mn = min(mn, v);
            mx = max(mx, v);
        }
        return {mn, mx};
    }

    bool pointInPolygonStrict(const Polygon& poly, const Vec& q) const {
        if (q.x < poly.box.minx - EPS || q.x > poly.box.maxx + EPS || q.y < poly.box.miny - EPS || q.y > poly.box.maxy + EPS) {
            return false;
        }
        bool inside = false;
        const int n = static_cast<int>(poly.p.size());
        for (int i = 0, j = n - 1; i < n; j = i++) {
            const Vec& a = poly.p[j];
            const Vec& b = poly.p[i];
            if (onSegment(a, b, q)) return false;
            const bool cond = ((a.y > q.y) != (b.y > q.y));
            if (!cond) continue;
            const double xAtY = a.x + (b.x - a.x) * (q.y - a.y) / (b.y - a.y);
            if (xAtY > q.x + EPS) inside = !inside;
        }
        return inside;
    }

    bool pointInPolygonStrictShifted(const Polygon& poly, const Vec& shift, const Vec& q) const {
        return pointInPolygonStrict(poly, q - shift);
    }

    bool collinearOverlapImpliesAreaOverlapShifted(const Vec& shift, int ai, int bj) const {
        const Vec a = A.p[ai];
        const Vec b = A.p[(ai + 1) % A.p.size()];
        const Vec c = B.p[bj] + shift;
        const Vec d = B.p[(bj + 1) % B.p.size()] + shift;
        const Vec ab = b - a;
        if (sgn(cross2(ab, c - a)) != 0 || sgn(cross2(ab, d - a)) != 0) return false;

        double t1, t2;
        if (fabs(ab.x) >= fabs(ab.y)) {
            if (fabs(ab.x) <= EPS) return false;
            t1 = (c.x - a.x) / ab.x;
            t2 = (d.x - a.x) / ab.x;
        } else {
            if (fabs(ab.y) <= EPS) return false;
            t1 = (c.y - a.y) / ab.y;
            t2 = (d.y - a.y) / ab.y;
        }

        const double lo = max(0.0, min(t1, t2));
        const double hi = min(1.0, max(t1, t2));
        if (hi - lo <= EPS) return false;

        const Vec mid = a + ab * ((lo + hi) * 0.5);
        constexpr double DELTA = 1e-7;
        const Vec nP = unitLeftNormal(a, b);
        const Vec nQ = unitLeftNormal(c, d);
        return pointInPolygonStrictShifted(B, shift, mid + nP * DELTA) || pointInPolygonStrict(A, mid + nQ * DELTA);
    }

    static void buildEdges(const Polygon& poly, vector<SegItem>& edges) {
        edges.clear();
        edges.reserve(poly.p.size());
        const int n = static_cast<int>(poly.p.size());
        for (int i = 0; i < n; ++i) {
            const Vec& a = poly.p[i];
            const Vec& b = poly.p[(i + 1) % n];
            edges.push_back({a, b, make_box(a, b), i});
        }
    }

    static int buildBvhRec(const vector<SegItem>& items, vector<int>& order, vector<BVHNode>& tree, int l, int r) {
        const int id = static_cast<int>(tree.size());
        tree.push_back(BVHNode());
        BVHNode& node = tree.back();
        node.start = l;
        node.end = r;
        for (int i = l; i < r; ++i) node.box.addBox(items[order[i]].box);
        if (r - l <= 12) return id;

        const int axis = (node.box.maxx - node.box.minx >= node.box.maxy - node.box.miny) ? 0 : 1;
        const int mid = (l + r) >> 1;
        nth_element(order.begin() + l, order.begin() + mid, order.begin() + r,
                    [&](int ia, int ib) {
                        const double ca = axis == 0 ? items[ia].box.minx + items[ia].box.maxx : items[ia].box.miny + items[ia].box.maxy;
                        const double cb = axis == 0 ? items[ib].box.minx + items[ib].box.maxx : items[ib].box.miny + items[ib].box.maxy;
                        return ca < cb;
                    });
        node.l = buildBvhRec(items, order, tree, l, mid);
        node.r = buildBvhRec(items, order, tree, mid, r);
        return id;
    }

    static void buildBVH(const vector<SegItem>& items, vector<int>& order, vector<BVHNode>& tree) {
        order.resize(items.size());
        for (size_t i = 0; i < items.size(); ++i) order[i] = static_cast<int>(i);
        tree.clear();
        tree.reserve(items.empty() ? 0 : items.size() * 2);
        if (!items.empty()) buildBvhRec(items, order, tree, 0, static_cast<int>(items.size()));
    }

    void buildConfigurationSegments() {
        cfgSegs.clear();
        cfgSegs.reserve(static_cast<size_t>(2) * A.p.size() * B.p.size());
        const int an = static_cast<int>(A.p.size());
        const int bn = static_cast<int>(B.p.size());

        for (int i = 0; i < an; ++i) {
            const Vec a1 = A.p[i];
            const Vec a2 = A.p[(i + 1) % an];
            for (int j = 0; j < bn; ++j) {
                const Vec s1 = a1 - B.p[j];
                const Vec s2 = a2 - B.p[j];
                cfgSegs.push_back({s1, s2, make_box(s1, s2), 0});
            }
        }
        for (int i = 0; i < an; ++i) {
            const Vec a = A.p[i];
            for (int j = 0; j < bn; ++j) {
                const Vec s1 = a - B.p[j];
                const Vec s2 = a - B.p[(j + 1) % bn];
                cfgSegs.push_back({s1, s2, make_box(s1, s2), 0});
            }
        }
    }

    void addAxisIfUnique(const Vec& axis) {
        for (const AxisInfo& info : satAxes) {
            if (fabs(dot(info.axis, axis)) > 1.0 - 1e-12) return;
        }
        const auto pa = projectPolygonBase(A, axis);
        const auto pb = projectPolygonBase(B, axis);
        satAxes.push_back({axis, pa.first, pa.second, pb.first, pb.second});
    }

    void buildSatAxes() {
        satAxes.clear();
        satAxes.reserve(A.p.size() + B.p.size());
        for (const Polygon* poly : array<const Polygon*, 2>{&A, &B}) {
            const int n = static_cast<int>(poly->p.size());
            for (int i = 0; i < n; ++i) {
                Vec e = poly->p[(i + 1) % n] - poly->p[i];
                Vec axis(-e.y, e.x);
                const double l = length(axis);
                if (l <= EPS) continue;
                axis = axis / l;
                addAxisIfUnique(axis);
            }
        }
    }

    bool queryEdgePairOverlapDual(const Vec& shift, const Vec& negShift) const {
        if (aEdgeTree.empty() || bEdgeTree.empty()) return false;

        vector<pair<int, int>> stack;
        stack.reserve(64);
        stack.push_back({0, 0});

        while (!stack.empty()) {
            const auto [aNodeId, bNodeId] = stack.back();
            stack.pop_back();
            const BVHNode& na = aEdgeTree[aNodeId];
            const BVHNode& nb = bEdgeTree[bNodeId];
            if (!na.box.shifted(negShift).overlaps(nb.box)) continue;

            if (na.l < 0 && nb.l < 0) {
                for (int ta = na.start; ta < na.end; ++ta) {
                    const SegItem& sa = AEdges[aEdgeOrder[ta]];
                    const AABB saBox = sa.box.shifted(negShift);
                    if (!saBox.overlaps(nb.box)) continue;
                    const Vec qa = sa.a + negShift;
                    const Vec qb = sa.b + negShift;
                    for (int tb = nb.start; tb < nb.end; ++tb) {
                        const SegItem& sb = BEdges[bEdgeOrder[tb]];
                        if (!saBox.overlaps(sb.box)) continue;
                        if (segProperIntersect(qa, qb, sb.a, sb.b)) return true;
                        if (collinearOverlapImpliesAreaOverlapShifted(shift, sa.idx, sb.idx)) return true;
                    }
                }
                continue;
            }

            if (na.l < 0) {
                stack.push_back({aNodeId, nb.l});
                stack.push_back({aNodeId, nb.r});
                continue;
            }
            if (nb.l < 0) {
                stack.push_back({na.l, bNodeId});
                stack.push_back({na.r, bNodeId});
                continue;
            }

            const int aCount = na.end - na.start;
            const int bCount = nb.end - nb.start;
            bool splitA = (aCount >= bCount);
            if (aCount == bCount) splitA = box_area(na.box) >= box_area(nb.box);
            if (splitA) {
                stack.push_back({na.l, bNodeId});
                stack.push_back({na.r, bNodeId});
            } else {
                stack.push_back({aNodeId, nb.l});
                stack.push_back({aNodeId, nb.r});
            }
        }

        return false;
    }

    bool interiorsOverlapShifted(const Vec& shift, const Vec& negShift) const {
        if (!A.box.overlaps(B.box.shifted(shift))) return false;
        if (queryEdgePairOverlapDual(shift, negShift)) return true;
        for (const Vec& p : A.p) {
            if (pointInPolygonStrictShifted(B, shift, p)) return true;
        }
        for (const Vec& p : B.p) {
            if (pointInPolygonStrict(A, p + shift)) return true;
        }
        return false;
    }

    Vec convexMtvFast(const Vec& shift) const {
        double minOverlap = INF;
        Vec bestAxis;
        for (const AxisInfo& info : satAxes) {
            const double s = dot(shift, info.axis);
            const double bMin = info.bMin0 + s;
            const double bMax = info.bMax0 + s;
            if (info.aMax <= bMin + EPS || bMax <= info.aMin + EPS) return {};
            const double overlap = min(info.aMax, bMax) - max(info.aMin, bMin);
            if (overlap < minOverlap) {
                minOverlap = overlap;
                bestAxis = info.axis;
            }
        }
        Vec dir = (B.center + shift) - A.center;
        if (dot(bestAxis, dir) < 0) bestAxis = bestAxis * -1.0;
        return bestAxis * minOverlap;
    }

    Vec nonconvexExactBvh(const Vec& shift) const {
        if (cfgTree.empty()) return {};
        double best2 = INF;
        Vec best;
        priority_queue<HeapNode> pq;
        pq.push({point_aabb_dist2(shift, cfgTree[0].box), 0});
        while (!pq.empty()) {
            const HeapNode cur = pq.top();
            pq.pop();
            if (cur.key >= best2 - 1e-18) break;
            const BVHNode& node = cfgTree[cur.nodeId];
            if (node.l < 0) {
                for (int t = node.start; t < node.end; ++t) {
                    const SegItem& s = cfgSegs[cfgOrder[t]];
                    const double lb = point_aabb_dist2(shift, s.box);
                    if (lb >= best2 - 1e-18) continue;
                    const Vec p = closestPointOnSegment(shift, s.a, s.b);
                    const double d2 = norm2(p - shift);
                    if (d2 >= best2 - 1e-18) continue;
                    if (!interiorsOverlapShifted(p, neg(p))) {
                        best2 = d2;
                        best = p - shift;
                    }
                }
            } else {
                const double dl = point_aabb_dist2(shift, cfgTree[node.l].box);
                const double dr = point_aabb_dist2(shift, cfgTree[node.r].box);
                if (dl < best2 - 1e-18) pq.push({dl, node.l});
                if (dr < best2 - 1e-18) pq.push({dr, node.r});
            }
        }
        return (best2 < INF / 2) ? best : Vec();
    }

};

}  // namespace

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    Solver solver;
    solver.readInput();
    if (!solver.valid()) return 0;

    string ok;
    cin >> ok;
    if (ok != "OK") return 0;

    solver.preprocess();
    cout << "OK\n";
    cout.flush();

    int m;
    cin >> m;
    vector<Vec> queries(m);
    for (int i = 0; i < m; ++i) cin >> queries[i].x >> queries[i].y;
    cin >> ok;
    if (ok != "OK") return 0;

    for (const Vec& q : queries) {
        Vec ans = solver.solve(q);
        if (fabs(ans.x) < ZERO_EPS) ans.x = 0.0;
        if (fabs(ans.y) < ZERO_EPS) ans.y = 0.0;
        cout << fixed << setprecision(5) << ans.x << ' ' << ans.y << '\n';
        cout.flush();
    }

    cout << "OK\n";
    cout.flush();
    return 0;
}
