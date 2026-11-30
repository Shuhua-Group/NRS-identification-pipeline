// Run in a fresh working directory, or use examples/run_example.sh.
#include "endmapping.h"
#include <random>

int main(int argc, char** argv) {
    const std::string key = argc == 2 ? argv[1] : "ReferenceFasta";
    if (argc > 2 || (key != "ReferenceFasta" && key != "Grch38Noalt")) return 1;
    std::mt19937 random(42);
    const auto bases = [&](size_t count) {
        std::string sequence;
        for (size_t i = 0; i < count; ++i) sequence += "ACGT"[random() % 4];
        return sequence;
    };
    const std::string anchor = bases(150);
    std::string queries = "queries.fa";
    std::ofstream(queries) << ">k1\n" << anchor << bases(450) << "\n>k2\n" << bases(450) << anchor << '\n';
    if (std::system("samtools faidx queries.fa") != 0) return 1;
    std::ofstream placements("placements.tsv");
    placements << "chr19_length\tcontig\tplaced_end\tinsertion_position\n";
    for (int size : {4000, 5500}) {
        const std::string folder = std::to_string(size) + "/";
        fs::create_directory(folder);
        std::string reference = folder + "ref.fa";
        std::ofstream(reference) << ">chr19\n" << std::string(size - 230, 'N') << anchor
                                 << std::string(80, 'N') << "\n>chrM\nACGT\n>chr19_random\nACGT\n";
        if (std::system(("samtools faidx " + reference).c_str()) != 0) return 1;
        const std::string profile = folder + "part1.conf";
        std::ofstream(profile) << key << " = " << reference
                               << "\nIniEnv = :;\nnucmerL = 15\nnucmerB = 1\nnucmerC = 15\nEndDist = 5\n";
        Config::load(profile);
        const auto lengths = readChromosomeLengths(Config::referenceFasta());
        if (lengths.size() != 1 || lengths.at("chr19") != size) return 1;
        std::string mate = folder + "mates.txt";
        std::ofstream positions(mate);
        for (int i = 0; i < 4; ++i) {
            const int start = size - 300 + i * 4;
            positions << "read" << i << (i < 2 ? " k1 + 0 100 " : " k2 + 500 600 ")
                      << "600 chr19 + " << start << ' ' << start + 99 << '\n';
        }
        positions.close();
        std::vector<std::string> samples;
        std::string output = folder;
        Endmapping mapping(Read2CleanCon(samples, output), lengths);
        const auto calls = mapping.contigMapping(mate, 150, 3000, 150, output, queries);
        const auto& left = calls.at("k1");
        const auto& right = calls.at("k2");
        if (!left.leftMatch || left.rightMatch || right.leftMatch || !right.rightMatch ||
            left.leftMatchInfo.RefEND != size || right.rightMatchInfo.RefEND != size ||
            left.leftMatchInfo.InsertPoint != size - 80 || right.rightMatchInfo.InsertPoint != size - 229) {
            std::cerr << "Wrong window or insertion position for chr19 length " << size << '\n';
            return 1;
        }
        placements << lengths.at("chr19") << "\tk1\tleft\t" << left.leftMatchInfo.InsertPoint << '\n'
                   << lengths.at("chr19") << "\tk2\tright\t" << right.rightMatchInfo.InsertPoint << '\n';
    }
    placements.close();
    if (!placements) return 1;
    std::cout << "PASS: both windows use the current FASTA index.\n";
}
