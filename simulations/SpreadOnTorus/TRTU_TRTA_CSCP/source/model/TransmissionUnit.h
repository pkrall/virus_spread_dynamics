#pragma once
#include <cstddef>
#include <memory>
#include <vector>

#include "../services/Configuration.h"

namespace model
{
	class Cell;

	// transmission units are collections of cells representing subsets of the complete population.
	// spread dynamics are defined per unit. the subsets may change over time
	class TransmissionUnit : private std::vector<Cell*>
	{
	protected:
		explicit TransmissionUnit(services::TransmissionUnitConfiguration, std::vector<Cell*>);
	public:
		~TransmissionUnit() = default;
	private:
		const services::TransmissionUnitConfiguration unit_configuration;		
	};
} // namespace model
