#pragma once
#include "SimulationConfig.h"

class Simulation;
struct RenderableSimulation;

class Air
{
public:
	Simulation & sim;
	int airMode;
	float ambientAirTemp;
	float edgePressure;
	float edgeVelocityX;
	float edgeVelocityY;
	float vorticityCoeff;
	int convectionMode;
	float ovx[AYCELLS][AXCELLS];
	float ovy[AYCELLS][AXCELLS];
	float opv[AYCELLS][AXCELLS];
	float ohv[AYCELLS][AXCELLS]; // Ambient Heat
	unsigned char bmap_blockair[AYCELLS][AXCELLS];
	unsigned char bmap_blockairh[AYCELLS][AXCELLS];
	float kernel[9];
	void make_kernel(void);
	static float vorticity(const RenderableSimulation & sm, int y, int x);
	void update_airh(void);
	void update_air(void);
	void update_airh_step(void);
	void update_air_step(void);
	void Clear();
	void ClearAirH();
	void Invert();
	void ApproximateBlockAirMaps(Rect<int> targetBlocks);
	Air(Simulation & sim);
};
