#include "Population.h"
#include "../services/Configuration.h"
#include "Cell.h"

#include <stdexcept>
#include <utility>
#include <ranges>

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

	// the complete population
	Population::Population(const services::Configuration& configuration)
		: std::vector<std::unique_ptr<Cell>>(make_cells(configuration.population_width, configuration.population_height))
		, std::map<services::TransmissionUnitConfiguration::KIND, std::vector<TransmissionUnit*>>{}
		, width(configuration.population_width)
		, height(configuration.population_height)
		
	{
		// build the transmission units map
		using KIND = services::TransmissionUnitConfiguration::KIND;
		constexpr auto all_kinds =
			std::views::iota(0, std::to_underlying(KIND::UNDEFINED))
			| std::views::transform([](auto k) { return static_cast<KIND>(k); });
		// std::map<int, int> m; m.
		for (KIND kind : all_kinds) { std::map<KIND, std::vector<TransmissionUnit*>>::emplace(kind, std::vector<TransmissionUnit*>{}); }
		// build subpopulations. by now, we will just partition the torus into adjacent disjoint groups (with size-1 groups allowed)
		// as we will simulate the superposition of in-group and random exposure, and positions of groups don't matter in this
		// simple setting. this may be replaced by something more sophisticate
	}

	Population::~Population() = default;

	Cell* Population::cell_at(int x, int y) const noexcept
	{
		return (*this)[static_cast<std::size_t>(wrap(y, height)) * static_cast<std::size_t>(width)
			+ static_cast<std::size_t>(wrap(x, width))].get();
	}
} // namespace model
