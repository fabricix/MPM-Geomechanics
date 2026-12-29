// SPDX-License-Identifier: MIT
// Copyright (c) 2021-2026 MPM-Geomechanics Development Team

#include <vector>
using std::vector;

#include <unordered_map>
using std::unordered_map;

#include <cmath>
#include <algorithm>
#include <set>
#include <array>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <functional>
using std::floor;

#include "Mesh/Mesh.h"
#include "Mesh/Node.h"
#include "Mesh/NodeMixture.h"
#include "Logger.h"
#include "Particle/Particle.h"

Mesh::Mesh() {

	nGhosts=2;
	nCells.setZero();
    cellDim.setZero();
    minLimit.setZero();
    maxLimit.setZero();
}

Mesh::~Mesh() {
    
}

//
// set methods
//

void Mesh::setCellDimension(double dx, double dy, double dz) {

    if (dx<=0.0 || dy<=0.0 || dz<=0.0)
    {
        Logger::warning("Cell dimension must be greater that 0");
        throw (0);
    }

    cellDim=Vector3d(dx,dy,dz);    
}

void Mesh::setCellDimension(const Vector3d& cdim) {

    setCellDimension(cdim.x(), cdim.y(), cdim.z());
}

void Mesh::setNumCells(int nx, int ny, int nz) {

    if (nx<=0 || ny<=0 || nz<=0) {
        
        Logger::warning("Number of cells must be greater that 0");
        throw (0);
    }

    nCells=Vector3i(nx,ny,nz);
}

void Mesh::setNumCells(const Vector3i& n) {

    setNumCells(n.x(), n.y(), n.z());
}

void Mesh::setNumGhosts(int ng) {

    if (ng<0){

        Logger::warning("Number of Ghosts must be positive");
        throw (0);
    }

    nGhosts=ng;
}

//
// get methods
//

double Mesh::getMinimumCellDimension() const {
    return std::ldexp(cellDim.minCoeff(), -static_cast<int>(refinementLevel));
}

Vector3i Mesh::getTotalCells() const { 
   
    return Vector3i(nCells.x()+nGhosts*2, nCells.y()+nGhosts*2, nCells.z()+nGhosts*2);
}

Vector3d Mesh::getGridCoordinates(const Vector3d& position) const {

    // grid coordinates
    const double i = (position.x()-minLimit.x())/cellDim.x()+nGhosts;
    const double j = (position.y()-minLimit.y())/cellDim.y()+nGhosts;
    const double k = (position.z()-minLimit.z())/cellDim.z()+nGhosts;

    // return vector of coordinates
    return Vector3d(i,j,k);
}

Vector3i Mesh::getParentNodeCoordinates(const Vector3d& position) const {

    // grid coordinates
    const Vector3d gridCoords = getGridCoordinates(position);
    
    // return the floor of the grid coordinates
    return Vector3i(int(floor(gridCoords.x())),int(floor(gridCoords.y())),int(floor(gridCoords.z())));
}

int Mesh::getCellIdbyPosition(const Vector3d& position) const {

    // parent node coordinate
    const Vector3i gridParentNodeCoords = getParentNodeCoordinates(position);
    const int i = gridParentNodeCoords.x();
    const int j = gridParentNodeCoords.y();
    const int k = gridParentNodeCoords.z();

    // cell id
    return ((j*nRows.x()+i)+(nRows.x()*nRows.y()*k));
}

int Mesh::getParentCellIdConstribution(const Vector3d& position) const {

    // parent node coordinates
	const Vector3i gridParentNodeCoords = getParentNodeCoordinates(position);
    const int pi=gridParentNodeCoords.x();
    const int pj=gridParentNodeCoords.y();
    const int pk=gridParentNodeCoords.z();

    // grid coordinates
    const Vector3d gridCoords = getGridCoordinates(position);
    const double gi=gridCoords.x();
    const double gj=gridCoords.y();
    const double gk=gridCoords.z();

    // relative distance to parent node
    const double relDx = gi-double(pi);
    const double relDy = gj-double(pj);
    const double relDz = gk-double(pk);

    // calculate the correct the parent node
    const int i = relDx<0.5 ? pi-1 : pi;
    const int j = relDy<0.5 ? pj-1 : pj;
    const int k = relDz<0.5 ? pk-1 : pk;

    // return the parent node of 27 node contribution
    return ((j*nRows.x()+i)+(nRows.x()*nRows.y()*k));
}

vector<int> Mesh::getNodesInCell(const Vector3d& position) const {
    
    const int cellId = getCellIdbyPosition(position);
    
    const int idNode1 = cellId;
    const int idNode2 = idNode1 + 1;
    const int idNode3 = idNode1 + nRows.x();
    const int idNode4 = idNode3 + 1;
    const int idNode5 = idNode1 + (nRows.x()*nRows.y());
    const int idNode6 = idNode2 + (nRows.x()*nRows.y());
    const int idNode7 = idNode3 + (nRows.x()*nRows.y());
    const int idNode8 = idNode4 + (nRows.x()*nRows.y());

    vector<int> v {idNode1,idNode2,idNode3,idNode4,idNode5,idNode6,idNode7,idNode8};
    return v;
}

Cell* Mesh::getContainingCell(const Vector3d& position) const {
    if (!position.allFinite() || !getIsInsideMesh(position) || gridCells.empty()) return nullptr;

    const auto physicalIndex = [&](int axis, std::int64_t scale) {
        const std::int64_t count = static_cast<std::int64_t>(nCells[axis]) * scale;
        const double local = (position[axis] - minLimit[axis]) / cellDim[axis];
        std::int64_t index = std::min(count - 1, static_cast<std::int64_t>(std::floor(local * scale)));
        const auto coordinate = [&](std::int64_t i) {
            return minLimit[axis] + (static_cast<double>(i) / scale) * cellDim[axis];
        };
        // Correct rounding when a coordinate lies exactly on a generated cell face.
        while (index > 0 && position[axis] < coordinate(index)) --index;
        while (index + 1 < count && position[axis] >= coordinate(index + 1)) ++index;
        return index;
    };

    if (!refined) {
        Vector3i index;
        for (int axis = 0; axis < 3; ++axis) {
            // The maximum physical boundary belongs to the last physical cell.
            index[axis] = static_cast<int>(physicalIndex(axis, 1)) + nGhosts;
        }
        const Vector3i total = getTotalCells();
        const size_t flat = static_cast<size_t>(index.x()) + static_cast<size_t>(total.x()) *
            (static_cast<size_t>(index.y()) + static_cast<size_t>(total.y()) * index.z());
        return flat < gridCells.size() ? gridCells[flat] : nullptr;
    }

    const std::int64_t scale = std::int64_t(1) << refinementLevel;
    std::array<std::int64_t, 3> positionIndex;
    for (int axis = 0; axis < 3; ++axis) {
        positionIndex[axis] = physicalIndex(axis, scale) + static_cast<std::int64_t>(nGhosts) * scale;
    }
    for (unsigned level = 0; level <= refinementLevel; ++level) {
        const std::int64_t width = scale >> level;
        const RefinementCellKey key = {level, (positionIndex[0] / width) * width,
            (positionIndex[1] / width) * width, (positionIndex[2] / width) * width};
        const auto found = refinedCells.find(key);
        if (found != refinedCells.end()) return found->second;
    }
    return nullptr;
}

void Mesh::getContributionNodes(const Vector3d& position, vector<int>& contributionIds) const {

    const int cellId = getParentCellIdConstribution(position);
    const int nXY = nRows.x()*nRows.y();
    const int nX = nRows.x();

    contributionIds.resize(27,0);

    contributionIds.at(0) = cellId+0;
    contributionIds.at(1) = cellId+1;
    contributionIds.at(2) = cellId+2;
    contributionIds.at(3) = cellId+nX+0;
    contributionIds.at(4) = cellId+nX+1;
    contributionIds.at(5) = cellId+nX+2;
    contributionIds.at(6) = cellId+nX+nX+0;
    contributionIds.at(7) = cellId+nX+nX+1;
    contributionIds.at(8) = cellId+nX+nX+2;

    contributionIds.at(9)  = cellId+0+nXY*1;
    contributionIds.at(10) = cellId+1+nXY*1;
    contributionIds.at(11) = cellId+2+nXY*1;
    contributionIds.at(12) = cellId+nX+0+nXY*1;
    contributionIds.at(13) = cellId+nX+1+nXY*1;
    contributionIds.at(14) = cellId+nX+2+nXY*1;
    contributionIds.at(15) = cellId+nX+nX+0+nXY*1;
    contributionIds.at(16) = cellId+nX+nX+1+nXY*1;
    contributionIds.at(17) = cellId+nX+nX+2+nXY*1;

    contributionIds.at(18) = cellId+0+nXY*2;
    contributionIds.at(19) = cellId+1+nXY*2;
    contributionIds.at(20) = cellId+2+nXY*2;
    contributionIds.at(21) = cellId+nX+0+nXY*2;
    contributionIds.at(22) = cellId+nX+1+nXY*2;
    contributionIds.at(23) = cellId+nX+2+nXY*2;
    contributionIds.at(24) = cellId+nX+nX+0+nXY*2;
    contributionIds.at(25) = cellId+nX+nX+1+nXY*2;
    contributionIds.at(26) = cellId+nX+nX+2+nXY*2;
}

//
// public methods
//

void Mesh::refineSurface(const vector<Vector3d>& points, int axis, double displacement,
                         unsigned level, unsigned layers, bool twoPhase) {
    using Key = RefinementCellKey; // level and minimum coordinates on the finest lattice
    using Pos = std::array<std::int64_t, 3>;
    const Vector3i total = getTotalCells();
    const size_t originalCount = static_cast<size_t>(total.x()) * total.y() * total.z();
    if (points.size() < 2 || axis < 0 || axis > 2 || level == 0 || level > 30 ||
        !std::isfinite(displacement) || displacement == 0 || gridCells.size() != originalCount ||
        gridNodes.size() != static_cast<size_t>(nRows.x()) * nRows.y() * nRows.z()) {
        Logger::warning("Invalid refinement surface or nonuniform initial grid"); throw 0;
    }
    if (!this->isTwoPhase && twoPhase) {
        Logger::warning("Cannot create two-phase nodes when refining a single-phase grid"); throw 0;
    }
    const bool createMixtureNodes = this->isTwoPhase;
    const std::int64_t scale = std::int64_t(1) << level;
    const size_t limit = 1000000;
    std::map<Key, size_t> leaves;
    for (int z=0; z<total.z(); ++z) for (int y=0; y<total.y(); ++y) for (int x=0; x<total.x(); ++x) {
        const size_t index = x + static_cast<size_t>(total.x()) * (y + static_cast<size_t>(total.y()) * z);
        leaves[{0, x*scale, y*scale, z*scale}] = index;
    }
    const auto split = [&](const Key& key) {
        auto it = leaves.find(key);
        if (it == leaves.end() || key[0] >= level || leaves.size() > limit - 7) {
            Logger::warning("Refinement exceeds the cell limit or attempts an invalid subdivision"); throw 0;
        }
        leaves.erase(it);
        const std::int64_t half = scale >> (key[0]+1);
        for (int z=0; z<2; ++z) for (int y=0; y<2; ++y) for (int x=0; x<2; ++x)
            leaves[{key[0]+1,key[1]+x*half,key[2]+y*half,key[3]+z*half}] = originalCount;
    };
    const auto locate = [&](const Pos& p) -> std::map<Key,size_t>::iterator {
        for (int a=0; a<3; ++a) if (p[a] < 0 || p[a] >= static_cast<std::int64_t>(total[a])*scale) return leaves.end();
        for (unsigned l=0; l<=level; ++l) {
            const std::int64_t size = scale >> l;
            auto it=leaves.find({l,(p[0]/size)*size,(p[1]/size)*size,(p[2]/size)*size});
            if (it!=leaves.end()) return it;
        }
        return leaves.end();
    };
    // Closed segment/rectangle intersection; a surface on a grid boundary selects both sides.
    const auto intersects = [&](const Vector3d& low, const Vector3d& high) {
        const double start=points.front()[axis], end=start+displacement;
        if (std::max(start,end)<low[axis] || std::min(start,end)>high[axis]) return false;
        for (size_t i=1; i<points.size(); ++i) {
            double t0=0.0,t1=1.0;
            for (int a=0; a<3 && t0<=t1; ++a) if (a!=axis) {
                const double p=points[i-1][a], d=points[i][a]-p;
                if (d==0.0) { if (p<low[a] || p>high[a]) t0=2.0; }
                else {
                    double u=(low[a]-p)/d, v=(high[a]-p)/d;
                    if (u>v) std::swap(u,v);
                    t0=std::max(t0,u); t1=std::min(t1,v);
                }
            }
            if (t0<=t1) return true;
        }
        return false;
    };
    std::vector<Key> pending;
    for (int z=0; z<nCells.z(); ++z) for (int y=0; y<nCells.y(); ++y) for (int x=0; x<nCells.x(); ++x) {
        Vector3d low=minLimit+Vector3d(x*cellDim.x(),y*cellDim.y(),z*cellDim.z());
        if (intersects(low,low+cellDim)) pending.push_back({0,(x+nGhosts)*scale,(y+nGhosts)*scale,(z+nGhosts)*scale});
    }
    if (pending.empty()) { Logger::warning("Refinement surface does not intersect the physical mesh"); throw 0; }
    std::set<Pos> region;
    while (!pending.empty()) {
        Key k=pending.back(); pending.pop_back();
        if (k[0]==level) { region.insert({k[1],k[2],k[3]}); continue; }
        split(k);
        const std::int64_t half=scale >> (k[0]+1);
        for (int z=0; z<2; ++z) for (int y=0; y<2; ++y) for (int x=0; x<2; ++x)
            pending.push_back({k[0]+1,k[1]+x*half,k[2]+y*half,k[3]+z*half});
    }
    std::set<Pos> frontier=region;
    for (unsigned layer=0; layer<layers && !frontier.empty(); ++layer) {
        std::set<Pos> next;
        for (const Pos& p:frontier) for (int dz=-1; dz<=1; ++dz) for (int dy=-1; dy<=1; ++dy) for (int dx=-1; dx<=1; ++dx) {
            if (std::abs(dx)+std::abs(dy)+std::abs(dz)==0 || std::abs(dx)+std::abs(dy)+std::abs(dz)>2) continue;
            Pos q={p[0]+dx,p[1]+dy,p[2]+dz}; bool inside=true;
            for (int a=0; a<3; ++a) if (q[a]<nGhosts*scale || q[a]>=(nGhosts+nCells[a])*scale) inside=false;
            if (inside && region.insert(q).second) next.insert(q);
        }
        for (const Pos& p:next) {
            auto it=locate(p);
            while (it!=leaves.end() && it->first[0]<level) { const Key k=it->first; split(k); it=locate(p); }
            if (it==leaves.end()) { Logger::warning("Cannot locate refinement layer cell"); throw 0; }
        }
        frontier.swap(next);
    }
    // A fine cell detects every coarser face/edge neighbour, including ghost cells.
    const auto physical = [&](const Key& key) {
        for (int a=0; a<3; ++a)
            if (key[a+1]<nGhosts*scale || key[a+1]>=(nGhosts+nCells[a])*scale) return false;
        return true;
    };
    for (;;) {
        std::set<Key> toSplit;
        for (const auto& entry:leaves) {
            const Key& k=entry.first; const std::int64_t size=scale >> k[0];
            for (int dz=-1; dz<=1; ++dz) for (int dy=-1; dy<=1; ++dy) for (int dx=-1; dx<=1; ++dx) {
                if (std::abs(dx)+std::abs(dy)+std::abs(dz)==0 || std::abs(dx)+std::abs(dy)+std::abs(dz)>2) continue;
                const int d[3]={dx,dy,dz}; Pos p;
                for (int a=0; a<3; ++a) p[a]=k[a+1]+(d[a]<0 ? -1 : (d[a]>0 ? size : (size-1)/2));
                auto neighbour=locate(p);
                if (neighbour!=leaves.end()) {
                    // Keep the exterior interpolation support at the boundary's resolution
                    const bool boundarySupport = physical(k) && !physical(neighbour->first) &&
                        k[0]>neighbour->first[0];
                    if (k[0]>neighbour->first[0]+1 || boundarySupport) toSplit.insert(neighbour->first);
                }
            }
        }
        if (toSplit.empty()) break;
        for (const Key& k:toSplit) split(k);
    }
    std::map<Pos,Node*> nodeMap;
    for (int z=0; z<nRows.z(); ++z) for (int y=0; y<nRows.y(); ++y) for (int x=0; x<nRows.x(); ++x) {
        const size_t index=x+static_cast<size_t>(nRows.x())*(y+static_cast<size_t>(nRows.y())*z);
        nodeMap[{x*scale,y*scale,z*scale}]=gridNodes.at(index);
    }
    std::vector<std::unique_ptr<Node>> newNodes;
    std::vector<std::unique_ptr<Cell>> newCells;
    vector<Cell*> finalCells;
    finalCells.reserve(leaves.size());
    for (const auto& entry:leaves) {
        const Key& k=entry.first;
        if (k[0]==0) { finalCells.push_back(gridCells.at(entry.second)); continue; }
        std::vector<Node*> corners; const std::int64_t size=scale >> k[0];
        for (int c=0; c<8; ++c) {
            Pos p={k[1]+(c&1)*size,k[2]+((c>>1)&1)*size,k[3]+((c>>2)&1)*size};
            auto found=nodeMap.find(p);
            if (found==nodeMap.end()) {
                if (gridNodes.size()+newNodes.size() >= static_cast<size_t>(std::numeric_limits<int>::max())) {
                    Logger::warning("Refinement exceeds node ID limit"); throw 0;
                }
                std::unique_ptr<Node> node(createMixtureNodes ? static_cast<Node*>(new NodeMixture()) : new Node());
                node->setId(static_cast<int>(gridNodes.size()+newNodes.size())); Vector3d position;
                for (int a=0; a<3; ++a) position[a]=minLimit[a]+(static_cast<double>(p[a])/scale-nGhosts)*cellDim[a];
                node->setCoordinates(position); Node* pointer=node.get(); newNodes.push_back(std::move(node));
                found=nodeMap.emplace(p,pointer).first;
            }
            corners.push_back(found->second);
        }
        std::unique_ptr<Cell> cell(new Cell()); cell->setNodes(corners); cell->computeVolume();
        finalCells.push_back(cell.get()); newCells.push_back(std::move(cell));
    }
    std::map<RefinementCellKey, Cell*> cellIndex;
    size_t leafIndex = 0;
    for (const auto& entry : leaves) cellIndex.emplace(entry.first, finalCells[leafIndex++]);
    gridNodes.reserve(gridNodes.size()+newNodes.size());
    std::set<Cell*> kept(finalCells.begin(),finalCells.end());
    // Local coordinates of the 12 edge midpoints followed by the 6 face centres.
    const int offsets[18][3]={{1,0,0},{1,2,0},{1,0,2},{1,2,2},{0,1,0},{2,1,0},
        {0,1,2},{2,1,2},{0,0,1},{2,0,1},{0,2,1},{2,2,1},{0,1,1},{2,1,1},
        {1,0,1},{1,2,1},{1,1,0},{1,1,2}};
    size_t index=0;
    for (const auto& entry:leaves) {
        const Key& k=entry.first; Cell* cell=finalCells[index++];
        const std::int64_t size=scale >> k[0];
        for (size_t n=0; n<18; ++n) {
            if (size<2) { cell->setHangingNode(static_cast<Cell::HangingNodePosition>(n),nullptr); continue; }
            Pos p={k[1]+offsets[n][0]*size/2,k[2]+offsets[n][1]*size/2,k[3]+offsets[n][2]*size/2};
            auto found=nodeMap.find(p);
            cell->setHangingNode(static_cast<Cell::HangingNodePosition>(n),found==nodeMap.end()?nullptr:found->second);
        }
    }
    for (Cell* c:gridCells) if (kept.count(c)==0) delete c;
    gridCells.swap(finalCells);
    for (auto& node:newNodes) gridNodes.push_back(node.release());
    for (auto& cell:newCells) cell.release();
    refinedCells.swap(cellIndex);
    refinementLevel = level;
    refined = true;
    buildHangingNodeConstraints();
    configureBoundaries();
    updateNodeBoundaryRegistry();
    if (this->isTwoPhase) {
        updateNodeFluidBoundaryRegistry();
    }
}

void Mesh::buildHangingNodeConstraints() {
    using Terms = vector<std::pair<int, double>>;
    struct Candidate { double volume; Terms terms; };
    vector<vector<Candidate>> candidates(gridNodes.size());
    for (Cell* cell : gridCells) {
        const auto corners = cell->getNodes();
        const Vector3d low = corners[0]->getCoordinates();
        const Vector3d dim = corners[7]->getCoordinates() - low;
        for (std::size_t i = 0; i < static_cast<std::size_t>(Cell::HangingNodePosition::Count); ++i) {
            Node* node = cell->getHangingNode(static_cast<Cell::HangingNodePosition>(i));
            if (!node) continue;
            const Vector3d local = (node->getCoordinates()-low).cwiseQuotient(dim);
            Terms terms;
            for (int j=0;j<8;++j) {
                double factor=1;
                for(int a=0;a<3;++a) factor *= (j & (1<<a)) ? local[a] : 1-local[a];
                if (factor > 1e-12) terms.emplace_back(corners[j]->getId(),factor);
            }
            if (node->getId()<0 || static_cast<size_t>(node->getId())>=candidates.size() || terms.empty())
                throw std::logic_error("Invalid hanging node constraint");
            candidates[node->getId()].push_back({cell->getVolume(),std::move(terms)});
        }
    }
    independentNodes.assign(gridNodes.size(), {});
    vector<int> state(gridNodes.size(),0);
    std::function<const Terms&(int)> resolve = [&](int id) -> const Terms& {
        if (id<0 || static_cast<size_t>(id)>=state.size() || state[id]==1)
            throw std::logic_error("Cyclic or invalid hanging node constraint");
        if (state[id]==2) return independentNodes[id];
        state[id]=1;
        if (candidates[id].empty()) independentNodes[id].emplace_back(id,1.0);
        else {
            auto& options=candidates[id];
            std::sort(options.begin(),options.end(),[](const Candidate& a,const Candidate& b){return a.volume>b.volume;});
            auto expand = [&](const Candidate& option) {
                std::map<int,double> result;
                for (const auto& term:option.terms)
                    for (const auto& master:resolve(term.first)) result[master.first]+=term.second*master.second;
                return result;
            };
            auto result=expand(options.front());
            for (size_t i=1;i<options.size();++i) {
                auto other=expand(options[i]);
                for (const auto& term:other) result.try_emplace(term.first,0.0);
                for (const auto& term:result)
                    if (std::abs(term.second-other[term.first])>1e-10)
                        throw std::logic_error("Incompatible hanging node constraints");
            }
            for (const auto& term:result) if (term.second>1e-14) independentNodes[id].push_back(term);
        }
        state[id]=2;
        return independentNodes[id];
    };
    for (size_t i=0;i<state.size();++i) resolve(static_cast<int>(i));
}

const vector<std::pair<int,double>>& Mesh::getIndependentNodes(int nodeId) const {
    if (!refined || nodeId<0 || static_cast<size_t>(nodeId)>=independentNodes.size())
        throw std::out_of_range("Invalid refined mesh node");
    return independentNodes[nodeId];
}

vector<Cell*> Mesh::getIntersectingCells(const Vector3d& low, const Vector3d& high) const {
    if (!refined) throw std::logic_error("Intersection search requires a refined mesh");
    const Vector3i total=getTotalCells();
    const Vector3d origin=minLimit-cellDim*static_cast<double>(nGhosts);
    int first[3],last[3];
    for (int a=0;a<3;++a) {
        const double end=origin[a]+total[a]*cellDim[a];
        const double tol=std::max(1.0,std::max(std::abs(origin[a]),std::abs(end)))*1e-12;
        if (!std::isfinite(low[a]) || !std::isfinite(high[a]) || low[a]>=high[a] || low[a]<origin[a]-tol || high[a]>end+tol)
            throw std::out_of_range("Particle domain extends outside the refined grid including ghost cells");
        first[a]=std::max(0,std::min(total[a]-1,static_cast<int>(std::floor((low[a]-origin[a])/cellDim[a]))));
        last[a]=std::max(0,std::min(total[a]-1,static_cast<int>(std::floor((high[a]-origin[a])/cellDim[a]))));
    }
    const std::int64_t scale=std::int64_t(1)<<refinementLevel;
    vector<Cell*> result;
    std::function<void(const RefinementCellKey&)> visit = [&](const RefinementCellKey& key) {
        const std::int64_t length=scale>>key[0];
        for(int a=0;a<3;++a) {
            const double a0=origin[a]+static_cast<double>(key[a+1])/scale*cellDim[a];
            const double a1=origin[a]+static_cast<double>(key[a+1]+length)/scale*cellDim[a];
            if (high[a]<=a0 || low[a]>=a1) return;
        }
        auto found=refinedCells.find(key);
        if(found!=refinedCells.end()){result.push_back(found->second);return;}
        if(static_cast<unsigned>(key[0])>=refinementLevel) throw std::logic_error("Missing refined mesh cell");
        const std::int64_t half=length/2;
        for(int z=0;z<2;++z)for(int y=0;y<2;++y)for(int x=0;x<2;++x)
            visit({key[0]+1,key[1]+x*half,key[2]+y*half,key[3]+z*half});
    };
    for(int z=first[2];z<=last[2];++z)for(int y=first[1];y<=last[1];++y)for(int x=first[0];x<=last[0];++x)
        visit({0,x*scale,y*scale,z*scale});
    return result;
}

void Mesh::createGrid(bool is_two_phase_simulation) {

    refined = false;
    refinedCells.clear();
    independentNodes.clear();
    refinementLevel = 0;
    this->isTwoPhase = is_two_phase_simulation;

    // set the rows in each direction
    nRows.x() = nCells.x()+2*nGhosts+1;
    nRows.y() = nCells.y()+2*nGhosts+1;
    nRows.z() = nCells.z()+2*nGhosts+1;

    // create the node vector
    gridNodes.clear();
    
    for (int i = 0; i < nRows.x()*nRows.y()*nRows.z() ; ++i) {

        gridNodes.push_back(is_two_phase_simulation ? new NodeMixture() : new Node());
    }

    // initialize nodes
    for (size_t i=0;i<gridNodes.size();i++){

    	gridNodes.at(i)->setCoordinates(Vector3d(0.0,0.0,0.0));
    }

    // create a grid
    for (int k=0; k<nRows.z(); k++)
    {
        for(int j=0; j<nRows.y(); j++)
        {
            for(int i=0; i<nRows.x(); i++)
            {
                // grid node coordinates
                double x = (i-nGhosts)*cellDim.x()+minLimit.x();
                double y = (j-nGhosts)*cellDim.y()+minLimit.y();
                double z = (k-nGhosts)*cellDim.z()+minLimit.z();

                // grid node id
                int nodeId=(j*nRows.x()+i)+(nRows.y()*nRows.x()*k);

                // set node id
                gridNodes[nodeId]->setId(nodeId);

                // grid node position
                gridNodes[nodeId]->setCoordinates(Vector3d(x,y,z));
            }
        }
    }

    gridCells.clear();

    for (int k = 0; k < nCells.z()+2*nGhosts; k++) {
        for (int j = 0; j < nCells.y()+2*nGhosts; j++) {
            for (int i = 0; i < nCells.x()+2*nGhosts; i++) {
                
                // central position of the cell
                Vector3d cellPosition = Vector3d(
                    (i - nGhosts + 0.5) * cellDim.x() + minLimit.x(),
                    (j - nGhosts + 0.5) * cellDim.y() + minLimit.y(),
                    (k - nGhosts + 0.5) * cellDim.z() + minLimit.z()
                );

                // get nodes in cell
                vector<int> nodeIds = getNodesInCell(cellPosition);

                // create cell
                Cell* cell = new Cell();

                // set nodes in cell
                std::vector<Node*> nodes;
                for (int id : nodeIds) {
                    nodes.push_back(gridNodes[id]);
                }
				cell->setNodes(nodes);

                // compute cell volume
                cell->computeVolume();

                // store the cell
                gridCells.push_back(cell);
            }
        }
    }

    // set max limits of the mesh
    maxLimit.x()=nCells.x()*cellDim.x()+minLimit.x();
    maxLimit.y()=nCells.y()*cellDim.y()+minLimit.y();
    maxLimit.z()=nCells.z()*cellDim.z()+minLimit.z();

    // Update boundaries and synchronize node registry
    configureBoundaries();
    updateNodeBoundaryRegistry();
    if (this->isTwoPhase) {
        updateNodeFluidBoundaryRegistry();
    }
}

void Mesh::computeNodeVolumes() {

    if (refined) {
        vector<double> volumes(gridNodes.size(), 0.0);
        for (Cell* cell : gridCells) {
            const double sharedVolume = cell->getVolume() / 8.0;
            for (Node* node : cell->getNodes())
                for (const auto& master : getIndependentNodes(node->getId()))
                    volumes.at(master.first) += sharedVolume * master.second;
        }
        for (size_t i = 0; i < gridNodes.size(); ++i) gridNodes[i]->setVolume(volumes[i]);
        return;
    }

    // map of node volumes
    std::unordered_map<Node*, double> nodeVolumes;

    // initialize node volumes
    for (auto& node : gridNodes) {
        nodeVolumes[node] = 0.0;
    }

    // distribute the volume of each cell
    for (auto& cell : gridCells) {
        double sharedVolume = cell->getVolume() / 8.0;
        for (auto& node : cell->getNodes()) {
            nodeVolumes[node] += sharedVolume;
        }
    }

    // assign the volume to each node
    for (auto& node : gridNodes) {
        node->setVolume(nodeVolumes[node]);
    }
}

void Mesh::activateNodes(const vector<int>& nodesId,const bool activeValue) {

    for (size_t i = 0; i < nodesId.size(); ++i)
    {
        activateNode(nodesId.at(i),activeValue);
    }
}

void Mesh::setBoundaryRestrictionsSeismic() {

    // setup boundaries
	this->boundary.setRestrictions(Boundary::ABSORBING);
	this->boundary.setRestrictions(Boundary::BoundaryPlane::Z0, Boundary::BoundaryType::EARTHQUAKE);
    updateNodeBoundaryRegistry();
}

void Mesh::setBoundaryRestrictions(vector<Boundary::BoundaryType> restrictions) {
    if (restrictions.size() == 6) {
        this->boundary.setRestrictions(Boundary::BoundaryPlane::X0, restrictions.at(0));
        this->boundary.setRestrictions(Boundary::BoundaryPlane::Y0, restrictions.at(1));
        this->boundary.setRestrictions(Boundary::BoundaryPlane::Z0, restrictions.at(2));
        this->boundary.setRestrictions(Boundary::BoundaryPlane::Xn, restrictions.at(3));
        this->boundary.setRestrictions(Boundary::BoundaryPlane::Yn, restrictions.at(4));
        this->boundary.setRestrictions(Boundary::BoundaryPlane::Zn, restrictions.at(5));
        updateNodeBoundaryRegistry();
    }
    else {
        Logger::warning("Error setting the boundary conditions");
    }
}

void Mesh::setRestriction(Boundary::BoundaryPlane plane, Boundary::BoundaryType restriction) {
	this->boundary.setRestrictions(plane, restriction);
    updateNodeBoundaryRegistry();
}

void Mesh::setBoundaryRestrictionsFluid(vector<Boundary::BoundaryType> restrictions) {

    // verify if there are restrictions to the six planes
    if (restrictions.size()==6)
    {
        this->boundary.setRestrictionsFluid(Boundary::BoundaryPlane::X0, restrictions.at(0));
        this->boundary.setRestrictionsFluid(Boundary::BoundaryPlane::Y0, restrictions.at(1));
        this->boundary.setRestrictionsFluid(Boundary::BoundaryPlane::Z0, restrictions.at(2));
        this->boundary.setRestrictionsFluid(Boundary::BoundaryPlane::Xn, restrictions.at(3));
        this->boundary.setRestrictionsFluid(Boundary::BoundaryPlane::Yn, restrictions.at(4));
        this->boundary.setRestrictionsFluid(Boundary::BoundaryPlane::Zn, restrictions.at(5));
        updateNodeFluidBoundaryRegistry();
    }
    else{
        Logger::warning("Error setting the boundary conditions in fluid");
    }
}

void Mesh::applyPlaneRestrictionToNodes(const vector<int>& nodeIds,
                                        Boundary::BoundaryPlane plane,
                                        Boundary::BoundaryType restriction,
                                        bool isFluid) {
    if (restriction == Boundary::FREE) return;

    // Determine normal axis to the boundary plane
    int normalAxis = 0;
    if (plane == Boundary::BoundaryPlane::Y0 || plane == Boundary::BoundaryPlane::Yn) {
        normalAxis = 1;
    }
    else if (plane == Boundary::BoundaryPlane::Z0 || plane == Boundary::BoundaryPlane::Zn) {
        normalAxis = 2;
    }

    for (int nodeId : nodeIds) {
        Node* node = gridNodes.at(nodeId);

        if (!isFluid) {
            if (restriction == Boundary::SLIDING) {
                // Roller condition: constrain only normal direction
                node->setBoundaryCondition(normalAxis, Boundary::SLIDING);
            }
            else if (restriction == Boundary::FIXED) {
                // Clamped condition: constrain all 3 Cartesian directions
                node->setBoundaryCondition(0, Boundary::FIXED);
                node->setBoundaryCondition(1, Boundary::FIXED);
                node->setBoundaryCondition(2, Boundary::FIXED);
            }
            else if (restriction == Boundary::EARTHQUAKE) {
                // Seismic base: apply across all 3 Cartesian components
                node->setBoundaryCondition(0, Boundary::EARTHQUAKE);
                node->setBoundaryCondition(1, Boundary::EARTHQUAKE);
                node->setBoundaryCondition(2, Boundary::EARTHQUAKE);
            }
            else if (restriction == Boundary::ABSORBING) {
                // Silent/absorbing boundary along the plane normal
                node->setBoundaryCondition(normalAxis, Boundary::ABSORBING);
            }
        }
        else if (this->isTwoPhase) {
            NodeMixture* nm = static_cast<NodeMixture*>(node);
            if (restriction == Boundary::SLIDING || restriction == Boundary::ABSORBING) {
                nm->setFluidBoundaryCondition(normalAxis, restriction);
            }
            else if (restriction == Boundary::FIXED) {
                nm->setFluidBoundaryCondition(0, Boundary::FIXED);
                nm->setFluidBoundaryCondition(1, Boundary::FIXED);
                nm->setFluidBoundaryCondition(2, Boundary::FIXED);
            }
        }
    }
}

void Mesh::updateNodeBoundaryRegistry() {
    for (Node* node : gridNodes) {
        node->resetBoundaryConditions();
    }

    applyPlaneRestrictionToNodes(boundary.getNodesPlaneX0(), Boundary::BoundaryPlane::X0, boundary.getRestriction(Boundary::BoundaryPlane::X0), false);
    applyPlaneRestrictionToNodes(boundary.getNodesPlaneY0(), Boundary::BoundaryPlane::Y0, boundary.getRestriction(Boundary::BoundaryPlane::Y0), false);
    applyPlaneRestrictionToNodes(boundary.getNodesPlaneZ0(), Boundary::BoundaryPlane::Z0, boundary.getRestriction(Boundary::BoundaryPlane::Z0), false);
    applyPlaneRestrictionToNodes(boundary.getNodesPlaneXn(), Boundary::BoundaryPlane::Xn, boundary.getRestriction(Boundary::BoundaryPlane::Xn), false);
    applyPlaneRestrictionToNodes(boundary.getNodesPlaneYn(), Boundary::BoundaryPlane::Yn, boundary.getRestriction(Boundary::BoundaryPlane::Yn), false);
    applyPlaneRestrictionToNodes(boundary.getNodesPlaneZn(), Boundary::BoundaryPlane::Zn, boundary.getRestriction(Boundary::BoundaryPlane::Zn), false);
}

void Mesh::updateNodeFluidBoundaryRegistry() {
    if (!this->isTwoPhase) return;

    for (Node* node : gridNodes) {
        static_cast<NodeMixture*>(node)->resetFluidBoundaryConditions();
    }

    applyPlaneRestrictionToNodes(boundary.getNodesPlaneX0(), Boundary::BoundaryPlane::X0, boundary.getRestrictionFluid(Boundary::BoundaryPlane::X0), true);
    applyPlaneRestrictionToNodes(boundary.getNodesPlaneY0(), Boundary::BoundaryPlane::Y0, boundary.getRestrictionFluid(Boundary::BoundaryPlane::Y0), true);
    applyPlaneRestrictionToNodes(boundary.getNodesPlaneZ0(), Boundary::BoundaryPlane::Z0, boundary.getRestrictionFluid(Boundary::BoundaryPlane::Z0), true);
    applyPlaneRestrictionToNodes(boundary.getNodesPlaneXn(), Boundary::BoundaryPlane::Xn, boundary.getRestrictionFluid(Boundary::BoundaryPlane::Xn), true);
    applyPlaneRestrictionToNodes(boundary.getNodesPlaneYn(), Boundary::BoundaryPlane::Yn, boundary.getRestrictionFluid(Boundary::BoundaryPlane::Yn), true);
    applyPlaneRestrictionToNodes(boundary.getNodesPlaneZn(), Boundary::BoundaryPlane::Zn, boundary.getRestrictionFluid(Boundary::BoundaryPlane::Zn), true);
}

//
// private methods
//

void Mesh::configureBoundaries(){
    
    // model's limits
    Vector3d minLimitsGhosts = minLimit;
    Vector3d maxLimitsGhosts = minLimit + Vector3d(nCells.x()*cellDim.x(), nCells.y()*cellDim.y(), nCells.z()*cellDim.z());

    // node vectors
    vector<int> nodesPlaneX0, nodesPlaneY0, nodesPlaneZ0;
    vector<int> nodesPlaneXn, nodesPlaneYn, nodesPlaneZn;

    // get boundary nodes
    for (size_t i = 0; i < gridNodes.size(); ++i)
    {
        // node coordinates
        Vector3d nodeCoordinates=gridNodes.at(i)->getCoordinates();
        
        // node id
        int nodeId = gridNodes.at(i)->getId();

        // plane X0
        if (nodeCoordinates.x()<=minLimitsGhosts.x())
        {
            nodesPlaneX0.push_back(nodeId);
        }
        // plane Y0
        if (nodeCoordinates.y()<=minLimitsGhosts.y())
        {
            nodesPlaneY0.push_back(nodeId);
        }
        
        // plane Z0
        if (nodeCoordinates.z()<=minLimitsGhosts.z())
        {
            nodesPlaneZ0.push_back(nodeId);
        }

        // plane Xn
        if (nodeCoordinates.x()>=maxLimitsGhosts.x())
        {
            nodesPlaneXn.push_back(nodeId);
        }

        // plane Yn
        if (nodeCoordinates.y()>=maxLimitsGhosts.y())
        {
            nodesPlaneYn.push_back(nodeId);
        }        

        // plane Zn
        if (nodeCoordinates.z()>=maxLimitsGhosts.z())
        {
            nodesPlaneZn.push_back(nodeId);
        }
    }

    // set vectors in structure
    boundary.setNodesPlaneX0(nodesPlaneX0);
    boundary.setNodesPlaneY0(nodesPlaneY0);
    boundary.setNodesPlaneZ0(nodesPlaneZ0);

    boundary.setNodesPlaneXn(nodesPlaneXn);
    boundary.setNodesPlaneYn(nodesPlaneYn);
    boundary.setNodesPlaneZn(nodesPlaneZn);
}

bool Mesh::getIsInsideMesh(const Vector3d& point) const {

    if (point.x()>maxLimit.x()||point.y()>maxLimit.y()||point.z()>maxLimit.z()) return false;
    if (point.x()<minLimit.x()||point.y()<minLimit.y()||point.z()<minLimit.z()) return false;
    return true;
}
