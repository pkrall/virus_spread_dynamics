#pragma once
#include <cstddef>
#include <memory>
#include <vector>

#include "../services/Configuration.h"

namespace model
{
	class Cell;
	class TransmissionUnit;

	// the complete population: width x height cells on a torus.
	// The cells are created in the constructor and live as long as the population.
	class Population : private std::vector<std::unique_ptr<Cell>>
		, private std::map<services::TransmissionUnitConfiguration::KIND, std::vector<TransmissionUnit*>>		
	{
	public:
		Population(const services::Configuration& configuration);
		~Population();

		Population(const Population&) = delete;
		Population& operator=(const Population&) = delete;

		int get_width() const noexcept { return width; }
		int get_height() const noexcept { return height; }

		// cell at (x, y); coordinates wrap around (torus), so -1 is the last column/row
		Cell* cell_at(int x, int y) const noexcept;

	private:
		const int width;
		const int height;
	};
} // namespace model
