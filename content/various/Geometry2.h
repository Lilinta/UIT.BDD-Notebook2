/**
 * Author: CP-Geo
 * License: CC0
 * Description: Geometry
 * Status: stress-tested
 */
const double PI = acos((double)-1);
typedef double T;
// 2. Basic
// 2.1 Points and vectors
struct pt {
    T x, y;
    pt operator+ (pt p) {return {x+p.x, y+p.y};}
    pt operator- (pt p) {return {x-p.x, y-p.y};}
    pt operator* (T d) {return {x*d, y*d};}
    pt operator/ (T d) {return {x/d, y/d};} // only for floating-point
};
bool operator==(pt a, pt b) {return a.x == b.x && a.y == b.y;}
bool operator!= (pt a, pt b) {return !(a == b);}
T sq(pt p) {return p.x*p.x + p.y*p.y;}
double abs(pt p) {return sqrt(sq(p));}
T dot(pt v, pt w) {return v.x*w.x + v.y*w.y;}
T cross(pt v, pt w) {return v.x*w.y - v.y*w.x;}
ostream& operator<<(ostream& os, pt p) {
    return os << '(' << p.x << ',' << p.y << ')';
}
template<typename T> int sgn(T x) {
    return (T(0) < x) - (x < T(0));
}

// 2.2 Transformation
pt translate(pt v, pt p) {return p+v;}
pt scale(pt c, double factor, pt p) { // scale around a center c
    return c + (p-c)*factor;
}
pt rot(pt p, double a) {
    return {p.x*cos(a) - p.y*sin(a),
            p.x*sin(a) + p.y*cos(a)};
    //return p * polar(1.0, a); // complex
}
pt perp(pt p) {return {-p.y, p.x};}
pt linearTransfo(pt p, pt q, pt r, pt fp, pt fq) {
    //return fp + (r-p)*(fq-fp)/(q-p); // complex
    pt pq = q-p, num{cross(pq, fq-fp), dot(pq, fq-fp)};
    return fp + pt{cross(r-p, num), dot(r-p, num)} / sq(pq);
}

// 2.3 Products and angles
bool isPerp(pt v, pt w) {return dot(v,w) == 0;}
double angle(pt v, pt w) { // [0, pi]
    double cosTheta = dot(v,w) / abs(v) / abs(w);
    return acos(max(-1.0, min(1.0, cosTheta)));
}
T orient(pt a, pt b, pt c) {return cross(b-a,c-a);}
bool inAngle(pt a, pt b, pt c, pt p) { // is p in angle BAC
    assert(orient(a, b, c) != 0);
    if (orient(a,b,c) < 0) swap(b, c);
    return orient(a,b,p) >= 0 && orient(a,c,p) <= 0;
}
double orientedAngle(pt a, pt b, pt c) {
    if (orient(a,b,c) >= 0) {
        return angle(b-a, c-a);
    } else {
        return 2*PI - angle(b-a,c-a);
    }
}
bool isConvex(vector<pt> p) {
    bool hasPos=false, hasNeg=false;
    for (int i=0, n=p.size(); i<n; i++) {
        int o = sgn(orient(p[i], p[(i+1)%n], p[(i+2)%n]));
        if (o > 0) hasPos = true;
        if (o < 0) hasNeg = true;
    }
    return !(hasPos && hasNeg);
}
bool half(pt p) {
    assert(p.x != 0 || p.y != 0);
    return p.y > 0 || (p.y == 0 && p.x < 0);
    /* pt v = {..., ...}
    return cross(v,p) < 0 || (cross(v,p) == 0 && dot(v,p) < 0);*/
}
void polarSort(vector<pt> &v) {
    sort(v.begin(), v.end(), [](pt v, pt w) {
        return make_tuple(half(v), 0, sq(v)) <
               make_tuple(half(w), cross(v,w), sq(w));
    });
}
void polarSortAround(pt o, vector<pt> &v) {
    sort(v.begin(), v.end(), [o](pt v, pt w) {
         return make_tuple(half(v-o),0) <
                make_tuple(half(w-o), cross(v-o, w-o));
    });
}
// 2.4 Lines
struct line { // ax+by = c
    pt v; T c; // v = (b,-a)
    line(pt _v, T _c) : v(_v), c(_c) {}
    line(T a, T b, T c) : v({b,-a}), c(c) {}
    line(pt p, pt q) : v(q-p), c(cross(v,p)) {}
    T side(pt p) {return cross(v,p)-c;}
    double dist(pt p) {return abs(side(p))/abs(v);}
    double sqDist(pt p) {return (double)side(p)*side(p)/sq(v);}
    line perpThrough(pt p) {return {p, p + perp(v)};}
    bool cmpProj(pt p, pt q) {return dot(v,p) < dot(v,q);}
    line translate(pt t) {return {v, c + cross(v,t)};}
    // - these require T = double
    line shiftLeft(double dist) {return {v, c + dist*abs(v)};}
    pt proj(pt p) {return p - perp(v)*side(p)/sq(v);}
    pt refl(pt p) {return p - perp(v)*2*side(p)/sq(v);}
};
bool inter(line l1, line l2, pt &out) {
    T d = cross(l1.v, l2.v);
    if (d == 0) return false;
    out = (l2.v*l1.c - l1.v*l2.c)/d; // requires double
    return true;
}
line bisector(line l1, line l2, bool interior) {
    assert(cross(l1.v, l2.v) != 0);
    double sign = interior ? 1 : -1;
    return {l2.v/abs(l2.v) + l1.v/abs(l1.v) * sign,
            l2.c/abs(l2.v) + l1.c/abs(l1.v) * sign};
}

// 2.5 Segments
bool inDisk(pt a, pt b, pt p) {
    return dot(a-p, b-p) <= 0;
}
bool onSegment(pt a, pt b, pt p) {
    return orient(a,b,p) == 0 && inDisk(a,b,p);
}
bool properInter(pt a, pt b, pt c, pt d, pt &out) {
    double oa = orient(c,d,a), ob = orient(c,d,b),
           oc = orient(a,b,c), od = orient(a,b,d);
    if (sgn(oa)*sgn(ob) < 0 && sgn(oc)*sgn(od) < 0) {
        out = (a*ob - b*oa) / (ob-oa);
        return true;
    }
    return false;
}
struct cmpX {
    bool operator()(pt a, pt b) {
        return make_pair(a.x, a.y) < make_pair(b.x, b.y);
    }
};
set<pt,cmpX> inters(pt a, pt b, pt c, pt d) {
    pt out;
    if (properInter(a,b,c,d,out)) return {out};
    set<pt,cmpX> s;
    if (onSegment(c,d,a)) s.insert(a);
    if (onSegment(c,d,b)) s.insert(b);
    if (onSegment(a,b,c)) s.insert(c);
    if (onSegment(a,b,d)) s.insert(d);
    return s;
}
double segPoint(pt a, pt b, pt p) {
    if (a != b) {
        line l(a,b);
        if (l.cmpProj(a,p) && l.cmpProj(p,b))
            return l.dist(p);
    }
    return min(abs(p-a), abs(p-b));
}
double segSeg(pt a, pt b, pt c, pt d) {
    pt dummy;
    if (properInter(a,b,c,d,dummy)) return 0;
    return min({segPoint(a,b,c), segPoint(a,b,d),
                segPoint(c,d,a), segPoint(c,d,b)});
}

// 2.6 Polygon
double areaTriangle(pt a, pt b, pt c) {
    return abs(cross(b-a, c-a)) / 2.0;
}
double areaPolygon(vector<pt> p) {
    double area = 0.0;
    for (int i = 0, n = p.size(); i < n; i++) {
        area += cross(p[i], p[(i+1)%n]);
    }
    return abs(area) / 2.0;
}
bool above(pt a, pt p) {
    return p.y >= a.y;
}
bool crossesRay(pt a, pt p, pt q) {
    return (above(a,q) - above(a,p)) * orient(a,p,q) > 0;
}
bool inPolygon(vector<pt> p, pt a, bool strict = true) {
    int numCrossings = 0;
    for (int i = 0, n = p.size(); i < n; i++) {
        if (onSegment(p[i], p[(i+1)%n], a))
            return !strict;
        numCrossings += crossesRay(a, p[i], p[(i+1)%n]);
    }
    return numCrossings&1;
}

// 2.7 Circles
pt circumCenter(pt a, pt b, pt c) {
    b = b-a, c = c-a;
    assert(cross(b, c) != 0);
    return a + perp(b*sq(c) - c*sq(b))/cross(b,c)/2;
}
int circleLine(pt o, double r, line l, pair<pt, pt> &out) {
    double h2 = r*r - l.sqDist(o);
    if (h2 >= 0) {
        pt p = l.proj(o); // midpoint
        pt h = l.v*sqrt(h2)/abs(l.v);
        out = {p-h, p+h};
    }
    return 1 + sgn(h2);
}
int circleCircle(pt o1, double r1, pt o2, double r2, pair<pt, pt> &out) {
    pt d=o2-o1; double d2=sq(d);
    if (d2 == 0) {assert(r1 != r2); return 0;}
    double pd = (d2 + r1*r1 - r2*r2)/2;
    double h2 = r1*r1 - pd*pd/d2;
    if (h2 >= 0) {
        pt p = o1 + d*pd/d2, h = perp(d)*sqrt(h2/d2);
        out = {p-h, p+h};
    }
    return 1 + sgn(h2);
}
int tangents(pt o1, double r1, pt o2, double r2, bool inner, vector<pair<pt,pt>> &out) {
    if (inner) r2 = -r2;
    pt d = o2-o1;
    double dr = r1-r2, d2 = sq(d), h2 = d2-dr*dr;
    if (d2 == 0 || h2 < 0) {assert(h2 != 0); return 0;}
    for (double sign : {-1,1}) {
        pt v = (d*dr + perp(d)*sqrt(h2)*sign)/d2;
        out.push_back({o1 + v*r1, o2 + v*r2});
    }
    return 1 + (h2 > 0);
}
// pick's theorem: A = i + b/2 - 1