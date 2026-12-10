#include <array>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

struct Carrier {
    unsigned epoch = 0;
    std::string picked = "-";
    std::string fitted = "K00";
    std::string next = "-";
    std::string relay = "-";
    std::string returned = "-";
    std::string late = "-";
    std::string last_order = "-";
    std::string last_command = "-";
    std::string last_plate = "-";
};

void print(const Carrier& carrier) {
    std::cout << "epoch=" << carrier.epoch << " picked=" << carrier.picked
              << " L01=" << carrier.fitted << " L02=" << carrier.next
              << " relay=" << carrier.relay << " returned=" << carrier.returned << " L16=" << carrier.late
              << " accepted=" << carrier.last_order << '\n';
}

int main(int argc, char** argv) {
    if (argc != 3 && argc != 8) return 2;
    try {
        const std::filesystem::path journal = argv[1];
        Carrier carrier;
        if (std::filesystem::exists(journal)) {
            std::ifstream input(journal);
            if (!(input >> carrier.epoch >> carrier.picked >> carrier.fitted >> carrier.next
                        >> carrier.relay >> carrier.returned >> carrier.late
                        >> carrier.last_order >> carrier.last_command >> carrier.last_plate)) return 3;
        }
        const std::string command = argv[2];
        if (command == "read" && argc == 3) {
            print(carrier);
            return 0;
        }
        if (argc != 8) return 2;
        const std::string plate = argv[3], order = argv[4], disposition = argv[7];
        if (order == carrier.last_order && order != "-") {
            if (command != carrier.last_command || plate != carrier.last_plate) return 8;
            print(carrier);
            return 0;
        }
        if (disposition != "moved" && disposition != "moved-no-reply" && disposition != "stayed") return 2;
        if (std::stoul(argv[5]) != carrier.epoch || std::stoul(argv[6]) != carrier.epoch + 1) return 9;
        const bool is_spare = plate == "K16" || plate == "K24" || plate == "K25";
        if (command == "remove-from-rack" && is_spare && carrier.picked == "-" && carrier.next != plate) {
            carrier.picked = plate;
        } else if (command == "fit-road-box" && is_spare && carrier.fitted == "K00" && carrier.relay == "-" &&
                   (carrier.picked == plate || (carrier.picked == "K16" && plate == "K24"))) {
            carrier.fitted = plate;
        } else if (command == "issue-next-box" && is_spare && carrier.next == "-" && carrier.picked != plate) {
            carrier.next = plate;
        } else if (command == "relay-box" && plate == "K00" && carrier.fitted == "K00" && carrier.relay == "-") {
            carrier.relay = "cold-store";
        } else if (command == "return-from-road" && plate == "K00" && carrier.fitted != "K00" && carrier.returned == "-") {
            carrier.returned = "K00";
        } else if (command == "issue-late-box" && plate == "K00" && carrier.returned == "K00" && carrier.late == "-") {
            carrier.late = "K00";
        } else {
            return 8;
        }
        if (disposition == "stayed") return 75;
        ++carrier.epoch;
        carrier.last_order = order;
        carrier.last_command = command;
        carrier.last_plate = plate;
        auto staged = journal;
        staged += ".stage";
        {
            std::ofstream write(staged);
            if (!(write << carrier.epoch << ' ' << carrier.picked << ' ' << carrier.fitted << ' '
                        << carrier.next << ' ' << carrier.relay << ' ' << carrier.returned << ' ' << carrier.late
                        << ' ' << carrier.last_order << ' ' << command << ' ' << plate << '\n')) return 3;
            write.close();
            if (!write) return 3;
        }
        std::filesystem::rename(staged, journal);
        if (disposition == "moved-no-reply") return 75;
        print(carrier);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
