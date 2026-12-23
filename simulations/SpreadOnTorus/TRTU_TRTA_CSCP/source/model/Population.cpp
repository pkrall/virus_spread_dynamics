#include "Population.h"

#include <stdexcept>

#include "Cell.h"
#include "../services/Configuration.h"

namespace model
{
	namespace
	{
		std::vector<std::unique_ptr<Cell>> make_cells(int width, int height)
		{
			if (width <= 0 || height <= 0)
				throw std::invalid_argument("CompletePopulation: width and height must be positive");

			std::vector<std::unique_ptr<Cell>> cells;
			cells.reserve(static_cast<std::size_t>(width) * static_cast<std::size_t>(height));
			for (int y = 0; y < height; ++y)
				for (int x = 0; x < width; ++x)
					cells.push_back(std::make_unique<Cell>(x, y));
			return cells;
		}

		std::vector<Cell*> raw_pointers(const std::vector<std::unique_ptr<Cell>>& cells)
		{
			std::vector<Cell*> raw;
			raw.reserve(cells.size());
			for (const auto& p : cells)
				raw.push_back(p.get());
			return raw;
		}

		int wrap(int value, int size) noexcept
		{
			const int r = value % size;
			return r < 0 ? r + size : r;
		}

	} // namespace

	// cell storage
	CellStorage::CellStorage(int width, int height)
		: owned_cells(make_cells(width, height))
	{}

	CellStorage::~CellStorage() = default;

	// subpopulations
	SubPopulation::SubPopulation(const services::GroupConfiguration& group_configuration, const std::vector<Cell*>& selection)
		: std::vector<Cell*>(selection)
		, group_configuration(group_configuration)
	{}

	SubPopulation::~SubPopulation() = default;

	// the complete population
	CompletePopulation::CompletePopulation(const services::GroupConfiguration& group_configuration, int width, int height)
		: CellStorage(width, height)                                   // 1st: creates and owns the cells
		, SubPopulation(group_configuration, raw_pointers(owned_cells)) // 2nd: the cells exist already
		, width(width)
		, height(height)
	{
		// build subpopulations. by now, we will just partition the torus into adjacent disjoint groups (with size-1 groups allowed)
		// as we will simulate the superposition of in-group and random exposure, and positions of groups don't matter in this
		// simple setting. this may be replaced by something more sophisticated later
		for (const auto& [group_characteristics, number_of_groups] : services::Configuration::get_instance().group_configurations)
		{
			for (int i = 0; i < number_of_groups; i++)
			{
				(void)group_characteristics; // TODO
			}
		}
	}

	CompletePopulation::~CompletePopulation() = default;

	Cell* CompletePopulation::cell_at(int x, int y) const noexcept
	{
		return get_cells()[static_cast<std::size_t>(wrap(y, height)) * static_cast<std::size_t>(width)
		                   + static_cast<std::size_t>(wrap(x, width))];
	}

} // namespace model
