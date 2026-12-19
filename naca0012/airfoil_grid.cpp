#include <iostream>
#include <vector>
#include <array>
#include <fstream>
#include <sstream>
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <string>
#include <stdexcept>

struct Vec2 {
    double x;
    double y;
};

struct Face {
    Vec2 normal;
    Vec2 midpoint;
    double length;
    int neighbor;
};

struct CellGeometry {
    Vec2 center;
    double area;
    std::array<Face, 4> faces;
};

int Nt = 0;
int Nr = 0;

const int FARFIELD = -1;
const int WALL = -2;

int nodeIndex(int i, int j) {
    return j * (Nt + 1) + i;
}

int cellIndex(int i, int j) {
    return j * Nt + i;
}

// Infer the dimensions from the indexed O-grid, including its repeated seam.
std::vector<Vec2> readMesh(const std::string& path) {
    std::ifstream in(path);
    std::string line;
    if (!std::getline(in,line)) throw std::runtime_error("Cannot read mesh: "+path);
    if (!line.empty() && line.back()=='\r') line.pop_back();
    if (line!="i,j,x,y") throw std::runtime_error("Expected mesh columns i,j,x,y");
    struct Node {int i,j; Vec2 p;};
    std::vector<Node> rows;
    while(std::getline(in,line)) {
        if(line.empty() || line=="\r") continue;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        Node n{};
        if(!(row>>n.i>>n.j>>n.p.x>>n.p.y) || n.i<0 || n.j<0 ||
           !std::isfinite(n.p.x) || !std::isfinite(n.p.y))
            throw std::runtime_error("Invalid mesh row");
        Nt=std::max(Nt,n.i);
        Nr=std::max(Nr,n.j);
        rows.push_back(n);
    }
    if(Nt<8 || Nt%2 || Nr<2 || (Nt+1LL)*(Nr+1LL)>2147483647LL ||
        (Nt+1LL)*(Nr+1LL)!=static_cast<long long>(rows.size()))
        throw std::runtime_error("Incomplete or invalid O-grid dimensions");
    std::vector<Vec2> nodes(rows.size());
    std::vector<bool> used(rows.size());
    for(const auto& n: rows) {
        int id=nodeIndex(n.i,n.j);
        if(used[id]) throw std::runtime_error("Duplicate mesh index");
        used[id]=true;
        nodes[id]=n.p;
    }
    for(int j=0;j<=Nr;++j) {
        auto a=nodes[nodeIndex(0,j)],b=nodes[nodeIndex(Nt,j)];
        if(std::hypot(a.x-b.x,a.y-b.y)>1e-10)
            throw std::runtime_error("Open periodic seam");
    }
    std::cout<<"Mesh "<<Nt<<" x "<<Nr<<" ("<<path<<")\n";
    return nodes;
}

CellGeometry buildCell(
    const std::vector<Vec2>& nodes,
    int i, int j
) {

    CellGeometry cell{};

    std::array<Vec2, 4> vertices = {
        nodes[nodeIndex(i, j)],
        nodes[nodeIndex(i, j + 1)],
        nodes[nodeIndex(i + 1, j + 1)],
        nodes[nodeIndex(i + 1, j)]
    };

    double twiceArea = 0.0;

    for (int k = 0; k < 4; k++) {

        Vec2 a = vertices[k];
        Vec2 b = vertices[(k + 1) % 4];

        double cross = a.x * b.y - b.x * a.y;

        twiceArea += cross;

        cell.center.x += (a.x + b.x) * cross;
        cell.center.y += (a.y + b.y) * cross;
    }

    cell.area = 0.5 * twiceArea;

    if (cell.area <= 0.0) {
        throw std::runtime_error(
            "Invalid cell area"
        );
    }

    cell.center.x /= 6.0 * cell.area;
    cell.center.y /= 6.0 * cell.area;

    for (int k = 0; k < 4; k++) {

        Vec2 a = vertices[k];
        Vec2 b = vertices[(k + 1) % 4];

        double dx = b.x - a.x;
        double dy = b.y - a.y;

        double length = std::hypot(dx, dy);

        cell.faces[k].length = length;
        cell.faces[k].midpoint = {0.5*(a.x+b.x), 0.5*(a.y+b.y)};

        cell.faces[k].normal = {
            dy / length,
            -dx / length
        };
    }

    cell.faces[0].neighbor =
        cellIndex((i - 1 + Nt) % Nt, j);

    cell.faces[1].neighbor =
        (j == Nr - 1)
        ? FARFIELD
        : cellIndex(i, j + 1);

    cell.faces[2].neighbor =
        cellIndex((i + 1) % Nt, j);

    cell.faces[3].neighbor =
        (j == 0)
        ? WALL
        : cellIndex(i, j - 1);

    return cell;
}

const double gamma_air = 1.4;

struct State2D {
    double rho;
    double momentumX;
    double momentumY;
    double energy;
};

State2D makeState(
    double rho, double u,
    double v, double p
) {
    return {
        rho,
        rho * u,
        rho * v,
        p / (gamma_air - 1.0)
        + 0.5 * rho * (u*u + v*v)
    };
}

double getPressure(const State2D& U) {

    double u = U.momentumX / U.rho;
    double v = U.momentumY / U.rho;

    return (gamma_air - 1.0) *
        (U.energy - 0.5 * U.rho * (u*u + v*v));
}

double getSoundSpeed(const State2D& U) {

    return std::sqrt(
        gamma_air * getPressure(U) / U.rho
    );
}

State2D physicalFlux(
    const State2D& U,
    Vec2 n
) {

    double u = U.momentumX / U.rho;
    double v = U.momentumY / U.rho;
    double p = getPressure(U);

    double un = u * n.x + v * n.y;

    return {
        U.rho * un,
        U.momentumX * un + p * n.x,
        U.momentumY * un + p * n.y,
        (U.energy + p) * un
    };
}

State2D rusanovFlux(
    const State2D& L,
    const State2D& R,
    Vec2 n
) {

    State2D FL = physicalFlux(L, n);
    State2D FR = physicalFlux(R, n);

    double unL =
        (L.momentumX * n.x +
         L.momentumY * n.y) / L.rho;

    double unR =
        (R.momentumX * n.x +
         R.momentumY * n.y) / R.rho;

    double smax = std::max(
        std::abs(unL) + getSoundSpeed(L),
        std::abs(unR) + getSoundSpeed(R)
    );

    return {
        0.5 * (FL.rho + FR.rho)
        - 0.5 * smax * (R.rho - L.rho),

        0.5 * (FL.momentumX + FR.momentumX)
        - 0.5 * smax * (R.momentumX - L.momentumX),

        0.5 * (FL.momentumY + FR.momentumY)
        - 0.5 * smax * (R.momentumY - L.momentumY),

        0.5 * (FL.energy + FR.energy)
        - 0.5 * smax * (R.energy - L.energy)
    };
}

void verifyFreestream(
    const std::vector<Vec2>& nodes
) {

    State2D U = makeState(1.0, 0.6, 0.3, 1.0);

    double maxResidual = 0.0;

    for (int j = 0; j < Nr; j++) {
        for (int i = 0; i < Nt; i++) {

            CellGeometry cell =
                buildCell(nodes, i, j);

            State2D residual{};

            for (const Face& face : cell.faces) {

                State2D F = rusanovFlux(
                    U, U, face.normal
                );

                residual.rho +=
                    F.rho * face.length;

                residual.momentumX +=
                    F.momentumX * face.length;

                residual.momentumY +=
                    F.momentumY * face.length;

                residual.energy +=
                    F.energy * face.length;
            }

            double error = std::max({
                std::abs(residual.rho),
                std::abs(residual.momentumX),
                std::abs(residual.momentumY),
                std::abs(residual.energy)
            }) / cell.area;

            maxResidual = std::max(
                maxResidual, error
            );
        }
    }

    std::cout << "\nFREESTREAM VERIFICATION\n";

    std::cout << "Maximum residual: "
              << maxResidual << "\n";
}

State2D reflectWall(
    const State2D& U,
    Vec2 n
) {

    State2D ghost = U;

    double mn =
        U.momentumX * n.x +
        U.momentumY * n.y;

    ghost.momentumX -= 2.0 * mn * n.x;
    ghost.momentumY -= 2.0 * mn * n.y;

    return ghost;
}

// Primitive variables: density, x velocity, y velocity, pressure.
using Primitive = std::array<double, 4>;

Primitive toPrimitive(const State2D& U) {
    return {U.rho, U.momentumX/U.rho,
            U.momentumY/U.rho, getPressure(U)};
}

struct GradientStencil {
    std::array<Vec2, 4> offset{};
    std::array<Vec2, 4> weight{};
};

// Precompute inverse-distance weighted least-squares operators.
// Ghost centers are reflected across the boundary face line.
std::vector<GradientStencil> buildStencils(
    const std::vector<CellGeometry>& geometry
) {
    std::vector<GradientStencil> stencils(geometry.size());
    for (int k = 0; k < (int)geometry.size(); ++k) {
        const auto& cell = geometry[k];
        auto& stencil = stencils[k];
        double xx = 0.0, xy = 0.0, yy = 0.0;
        std::array<double, 4> w{};
        for (int f = 0; f < 4; ++f) {
            const Face& face = cell.faces[f];
            Vec2 d{};
            if (face.neighbor >= 0) {
                const Vec2 c = geometry[face.neighbor].center;
                d = {c.x - cell.center.x, c.y - cell.center.y};
            } else {
                double distance =
                    (face.midpoint.x-cell.center.x)*face.normal.x +
                    (face.midpoint.y-cell.center.y)*face.normal.y;
                d = {2.0*distance*face.normal.x,
                     2.0*distance*face.normal.y};
            }
            double d2 = d.x*d.x+d.y*d.y;
            if (!(d2 > 1e-30))
                throw std::runtime_error("Degenerate reconstruction stencil");
            stencil.offset[f] = d;
            w[f] = 1.0/d2;
            xx += w[f]*d.x*d.x;
            xy += w[f]*d.x*d.y;
            yy += w[f]*d.y*d.y;
        }
        double det = xx*yy-xy*xy;
        if (!(det > 1e-12))
            throw std::runtime_error("Singular reconstruction matrix");
        for (int f = 0; f < 4; ++f) {
            Vec2 d = stencil.offset[f];
            stencil.weight[f] = {
                w[f]*(yy*d.x-xy*d.y)/det,
                w[f]*(xx*d.y-xy*d.x)/det
            };
        }
    }
    return stencils;
}

// An unlimited least-squares operator must recover a linear field.
void verifyLinearGradient(const std::vector<GradientStencil>& stencils) {
    double maxError = 0.0;
    for (const auto& stencil : stencils) {
        double gx = 0.0, gy = 0.0;
        for (int f = 0; f < 4; ++f) {
            Vec2 d = stencil.offset[f];
            double difference = 2.0*d.x - 3.0*d.y;
            gx += stencil.weight[f].x*difference;
            gy += stencil.weight[f].y*difference;
        }
        maxError = std::max(maxError, std::hypot(gx-2.0, gy+3.0));
    }
    std::cout << "Maximum unlimited linear-gradient error: "
              << maxError << "\n";
}

// Reconstruct face-centered primitive states using least squares and
// a componentwise Barth-Jespersen limiter.
using FaceStates = std::array<State2D, 4>;

std::vector<FaceStates> reconstructFaces(
    const std::vector<State2D>& cells,
    const std::vector<CellGeometry>& geometry,
    const std::vector<GradientStencil>& stencils,
    const State2D& freestream
) {
    std::vector<Primitive> q(cells.size());
    for (int k = 0; k < (int)cells.size(); ++k)
        q[k] = toPrimitive(cells[k]);

    const Primitive qInfinity = toPrimitive(freestream);
    std::vector<FaceStates> faces(cells.size());

    for (int k = 0; k < (int)cells.size(); ++k) {
        Primitive gx{}, gy{}, lo=q[k], hi=q[k];
        const auto& cell = geometry[k];
        for (int f = 0; f < 4; ++f) {
            const Face& face = cell.faces[f];
            Primitive qn = q[k];
            if (face.neighbor >= 0) {
                qn = q[face.neighbor];
            } else if (face.neighbor == FARFIELD) {
                qn = qInfinity;
            } else {
                // Slip-wall ghost: reverse normal velocity.
                double un = qn[1]*face.normal.x + qn[2]*face.normal.y;
                qn[1] -= 2.0*un*face.normal.x;
                qn[2] -= 2.0*un*face.normal.y;
            }
            Vec2 w = stencils[k].weight[f];
            for (int m = 0; m < 4; ++m) {
                double d = qn[m]-q[k][m];
                gx[m] += w.x*d;
                gy[m] += w.y*d;
                lo[m] = std::min(lo[m], qn[m]);
                hi[m] = std::max(hi[m], qn[m]);
            }
        }

        // Limit one slope per variable over all four face centers.
        std::array<Primitive, 4> delta{};
        Primitive phi{1.0, 1.0, 1.0, 1.0};
        for (int f = 0; f < 4; ++f) {
            Vec2 d{cell.faces[f].midpoint.x-cell.center.x,
                   cell.faces[f].midpoint.y-cell.center.y};
            for (int m = 0; m < 4; ++m) {
                double v = gx[m]*d.x+gy[m]*d.y;
                delta[f][m] = v;
                if (v > 1e-14)
                    phi[m] = std::min(phi[m], (hi[m]-q[k][m])/v);
                else if (v < -1e-14)
                    phi[m] = std::min(phi[m], (lo[m]-q[k][m])/v);
            }
        }
        for (int f = 0; f < 4; ++f) {
            Primitive r{};
            for (int m = 0; m < 4; ++m)
                r[m] = q[k][m] + std::max(0.0, phi[m])*delta[f][m];
            // Positivity guard: fall back to the cell average if needed.
            if (!(r[0] > 0.0) || !(r[3] > 0.0) ||
                !std::isfinite(r[0]) || !std::isfinite(r[1]) ||
                !std::isfinite(r[2]) || !std::isfinite(r[3]))
                r = q[k];
            faces[k][f] = makeState(r[0],r[1],r[2],r[3]);
        }
    }
    return faces;
}

std::vector<State2D> advanceEuler(
    const std::vector<State2D>& cells,
    const std::vector<CellGeometry>& geometry,
    const std::vector<GradientStencil>& stencils,
    const State2D& freestream,
    double dt
) {
    const auto reconstructed = reconstructFaces(cells,geometry,stencils,freestream);
    std::vector<State2D> updated = cells;
    for (int k = 0; k < (int)cells.size(); ++k) {
        State2D sum{};
        for (int f = 0; f < 4; ++f) {
            const Face& face = geometry[k].faces[f];
            const State2D& left = reconstructed[k][f];
            State2D F{};
            if (face.neighbor == WALL) {
                // Keep the same pressure-only slip-wall flux,
                // but now use reconstructed face pressure.
                double pWall = getPressure(left);
                F = {0.0, pWall*face.normal.x, pWall*face.normal.y, 0.0};
            } else {
                const State2D& right = (face.neighbor == FARFIELD)
                    ? freestream
                    : reconstructed[face.neighbor][(f+2)%4];
                F = rusanovFlux(left,right,face.normal);
            }
            sum.rho += F.rho*face.length;
            sum.momentumX += F.momentumX*face.length;
            sum.momentumY += F.momentumY*face.length;
            sum.energy += F.energy*face.length;
        }
        double factor = dt/geometry[k].area;
        updated[k].rho -= factor*sum.rho;
        updated[k].momentumX -= factor*sum.momentumX;
        updated[k].momentumY -= factor*sum.momentumY;
        updated[k].energy -= factor*sum.energy;
        if (!(updated[k].rho > 0.0) ||
            !(getPressure(updated[k]) > 0.0) ||
            !std::isfinite(getPressure(updated[k])))
            throw std::runtime_error("Nonphysical fluid state; reduce CFL");
    }
    return updated;
}

double calculateDt(
    const std::vector<State2D>& cells,
    const std::vector<CellGeometry>& geometry
) {

    const double CFL = 0.4;

    double maxSpeed = 0.0;

    for (const State2D& U : cells) {

        double u = U.momentumX / U.rho;
        double v = U.momentumY / U.rho;

        double speed =
            std::hypot(u, v) + getSoundSpeed(U);

        maxSpeed = std::max(maxSpeed, speed);
    }

    double dt = 1e30;

    for (const CellGeometry& cell : geometry) {

        double perimeter = 0.0;

        for (const Face& face : cell.faces) {
            perimeter += face.length;
        }

        double localDt =
            CFL * cell.area /
            (perimeter * maxSpeed);

        dt = std::min(dt, localDt);
    }

    return dt;
}





// Restart from a flow CSV exported by the same mesh and solver.
std::vector<State2D> readRestart(
    const std::string& path,
    const std::vector<CellGeometry>& geometry
) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open restart file: " + path);
    std::string line;
    std::getline(file,line); // header
    std::vector<State2D> cells(geometry.size());
    std::vector<bool> seen(geometry.size(),false);
    int count=0;
    while (std::getline(file,line)) {
        if (line.empty()) continue;
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        int i,j;
        double x,y,rho,u,v,p,mach;
        if (!(row >> i >> j >> x >> y >> rho >> u >> v >> p >> mach))
            throw std::runtime_error("Invalid restart CSV row");
        if (i<0 || i>=Nt || j<0 || j>=Nr)
            throw std::runtime_error("Restart mesh indices do not match");
        int k=cellIndex(i,j);
        if (seen[k] || std::hypot(x-geometry[k].center.x,y-geometry[k].center.y)>1e-9)
            throw std::runtime_error("Duplicate row or restart mesh mismatch");
        if (!(rho>0.0) || !(p>0.0) || !std::isfinite(u) || !std::isfinite(v) ||
            !std::isfinite(rho) || !std::isfinite(p) || !std::isfinite(x) || !std::isfinite(y))
            throw std::runtime_error("Invalid restart fluid state");
        seen[k]=true;
        cells[k]=makeState(rho,u,v,p);
        ++count;
    }
    if (count != (int)geometry.size())
        throw std::runtime_error("Restart CSV does not contain all cells");
    return cells;
}

struct AerodynamicForces {
    double cl,cd,maxCp;
};

// Integrate the same face pressures used by the pressure-only wall flux.
// Project the Cartesian force into lift and drag relative to the incoming flow.
AerodynamicForces calculateForces(
    const std::vector<State2D>& cells,
    const std::vector<CellGeometry>& geometry,
    const std::vector<GradientStencil>& stencils,
    const State2D& freestream,
    double alpha, double pInf, double qInf,
    std::ostream* wall = nullptr
) {
    const auto states=reconstructFaces(cells,geometry,stencils,freestream);
    double fx=0.0, fy=0.0, maxCp=-1e30;
    for (int i=0; i<Nt; ++i) {
        int k=cellIndex(i,0);
        const Face& face=geometry[k].faces[3];
        double pw=getPressure(states[k][3]);
        double cp=(pw-pInf)/qInf;
        maxCp=std::max(maxCp,cp);
        fx+=(pw-pInf)*face.normal.x*face.length;
        fy+=(pw-pInf)*face.normal.y*face.length;
        if (wall) {
            *wall << i << "," << face.midpoint.x << "," << face.midpoint.y
                  << "," << pw << "," << cp << "," << face.normal.x
                  << "," << face.normal.y << "," << face.length << "\n";
        }
    }
    // Chord=1 in the nondimensional mesh.
    return {(-fx*std::sin(alpha)+fy*std::cos(alpha))/qInf,
            (fx*std::cos(alpha)+fy*std::sin(alpha))/qInf,
            maxCp};
}

int run(int argc, char* argv[]) {
    if(argc<2) throw std::runtime_error("Provide a mesh CSV, end time, angle, and output prefix");
    const std::string meshPath=argv[1];
    --argc;
    ++argv;
    if (argc != 4 && argc != 6) {
        std::cout << "Usage: airfoil_grid mesh.csv end_time alpha_deg output_prefix [restart_csv restart_time]\n";
        return 1;
    }
    const double finalTime=std::stod(argv[1]);
    const double alphaDeg=std::stod(argv[2]);
    const double alpha=alphaDeg*std::acos(-1.0)/180.0;
    const std::string prefix=argv[3];
    const double startTime=(argc==6)? std::stod(argv[5]):0.0;
    if (!(finalTime>startTime) || !(startTime>=0.0) ||
        !std::isfinite(finalTime) || !std::isfinite(startTime) ||
        !std::isfinite(alphaDeg))
        throw std::runtime_error("Invalid run time or angle");
    if (argc==6 && prefix+"_flow.csv"==argv[4])
        throw std::runtime_error("Use a new output prefix to preserve restart data");

    auto nodes = readMesh(meshPath);
    for (auto suffix : {"_flow.csv","_wall.csv","_forces.csv","_residuals.csv"}) {
        if (std::ifstream(prefix+suffix))
            throw std::runtime_error("Output already exists. Choose a new prefix: "+prefix);
    }

    std::vector<CellGeometry> geometry;

    for (int j = 0; j < Nr; j++) {
        for (int i = 0; i < Nt; i++) {
            geometry.push_back(buildCell(nodes, i, j));
        }
    }

    const auto stencils = buildStencils(geometry);
    verifyLinearGradient(stencils);

    const double Mach = 0.5;
    const double rho = 1.0;
    const double p = 1.0;

    double a = std::sqrt(gamma_air * p / rho);

    State2D freestream =
        makeState(rho, Mach*a*std::cos(alpha), Mach*a*std::sin(alpha), p);

    std::vector<State2D> cells(
        Nt * Nr, freestream
    );

    if (argc==6) {
        cells=readRestart(argv[4],geometry);
        std::cout << "Restarted from " << argv[4] << " at t=" << startTime << "\n";
    }
    double time=startTime;
    const double qInf=0.5*rho*Mach*Mach*a*a;
    std::ofstream forceFile(prefix+"_forces.csv");
    if (!forceFile) throw std::runtime_error("Cannot create force history");
    forceFile.precision(12);
    forceFile << "iteration,time,cl,cd,max_cp\n";
    auto logForces=[&](int iteration,double t) {
        const auto f=calculateForces(cells,geometry,stencils,freestream,alpha,p,qInf);
        forceFile << iteration << "," << t << "," << f.cl << "," << f.cd << "," << f.maxCp << "\n";
    };
    logForces(0,time);

    int iterations = 0;

    std::ofstream residualFile(prefix+"_residuals.csv");

    if (!residualFile) {
        throw std::runtime_error(
            "Cannot create residual file"
        );
    }
    
    residualFile.precision(12);

    residualFile << "iteration,time,rms,max\n";

    std::cout << "NACA 0012 CFD SIMULATION\n";
    std::cout << "Total cells: " << cells.size() << "\n";
    std::cout << "Freestream Mach: " << Mach << "\n";
    std::cout << "Angle of attack (degrees): " << alphaDeg << "\n";

    while (time < finalTime) {

        double dt = calculateDt(cells, geometry);

        dt = std::min(dt, finalTime - time);

        // RK2 Stage 1

        auto stage1 = advanceEuler(
            cells, geometry, stencils, freestream, dt
        );

        // RK2 Stage 2

        auto stage2 = advanceEuler(
            stage1, geometry, stencils, freestream, dt
        );
        
        const bool report=iterations % 500 == 0 || time+dt>=finalTime;
        if (report) {

        double sumSquared = 0.0;
        double maxResidual = 0.0;

        for (int k = 0; k < (int)cells.size(); k++) {

            double r1 =
                0.5 * (stage2[k].rho -
                       cells[k].rho) / dt;

            double r2 =
                0.5 * (stage2[k].momentumX -
                       cells[k].momentumX) / dt;

            double r3 =
                0.5 * (stage2[k].momentumY -
                       cells[k].momentumY) / dt;

            double r4 =
                0.5 * (stage2[k].energy -
                       cells[k].energy) / dt;

            sumSquared +=
                r1*r1 + r2*r2 + r3*r3 + r4*r4;

            maxResidual = std::max({
                maxResidual,
                std::abs(r1),
                std::abs(r2),
                std::abs(r3),
                std::abs(r4)
            });
        }

        double rms = std::sqrt(
            sumSquared / (4.0 * cells.size())
        );

        residualFile << iterations + 1 << ","
                     << time + dt << ","
                     << rms << ","
                     << maxResidual << "\n";
    }

        for (int k = 0; k < (int)cells.size(); k++) {

            cells[k].rho =
                0.5 * (cells[k].rho + stage2[k].rho);

            cells[k].momentumX =
                0.5 * (cells[k].momentumX +
                       stage2[k].momentumX);

            cells[k].momentumY =
                0.5 * (cells[k].momentumY +
                       stage2[k].momentumY);

            cells[k].energy =
                0.5 * (cells[k].energy +
                       stage2[k].energy);
        }

        time += dt;
        iterations++;
        if (report) { logForces(iterations,time); forceFile.flush(); residualFile.flush(); }

        if (iterations % 1000 == 0) {

            std::cout << "Iteration: " << iterations
                      << " | Time: " << time << "\n";
        }
    }

    // Export results

    std::ofstream output(prefix+"_flow.csv");

    if (!output) {
        throw std::runtime_error(
            "Cannot create flow output"
        );
    }

    output.precision(17);

    output << "i,j,x,y,density,velocity_x,"
           << "velocity_y,pressure,mach\n";

    double minPressure = 1e30;
    double minDensity = 1e30;

    for (int j = 0; j < Nr; j++) {
        for (int i = 0; i < Nt; i++) {

            int k = cellIndex(i, j);

            const State2D& U = cells[k];

            double u = U.momentumX / U.rho;
            double v = U.momentumY / U.rho;

            double pressure = getPressure(U);

            double mach =
                std::hypot(u, v) / getSoundSpeed(U);

            minPressure = std::min(
                minPressure, pressure
            );

            minDensity = std::min(
                minDensity, U.rho
            );

            output << i << "," << j << ","
                   << geometry[k].center.x << ","
                   << geometry[k].center.y << ","
                   << U.rho << ","
                   << u << "," << v << ","
                   << pressure << ","
                   << mach << "\n";
        }
    }

    // Export the same face pressures used for force monitoring.
    std::ofstream wall(prefix+"_wall.csv");
    if (!wall) throw std::runtime_error("Cannot create wall results");
    wall.precision(12);
    wall << "i,x,y,pressure,cp,normal_x,normal_y,length\n";
    const auto forces=calculateForces(cells,geometry,stencils,freestream,alpha,p,qInf,&wall);
    std::cout << "\nSimulation completed!\n";
    std::cout << std::setprecision(12);
    std::cout << "Maximum wall Cp: " << forces.maxCp << "\n";
    std::cout << "Drag coefficient: " << forces.cd << "\n";
    std::cout << "Lift coefficient: " << forces.cl << "\n";
    std::cout << "Wall results: " << prefix << "_wall.csv\n";
    std::cout << "Final time: " << time << "\n";
    std::cout << "Iterations: " << iterations << "\n";
    std::cout << "Minimum pressure: " << minPressure << "\n";
    std::cout << "Minimum density: " << minDensity << "\n";
    std::cout << "Flow results: " << prefix << "_flow.csv\n";
    std::cout << "Force history: " << prefix << "_forces.csv\n";

    return 0;
}

int main(int argc,char* argv[]) {
    try { return run(argc,argv); }
    catch(const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
}
