
class Logger(object):
    '''
    Lightweight logging.
    TODO: replace with logging module
    '''
    def __init__(self, fh):
        self.log_fh = open(fh, 'w')

    def log(self, msg):
        '''
        Print to log file and stdout with a single command.

        '''
        print(msg, file=self.log_fh)
        print(msg)

class Config(object):
    def __init__(self, fh):
        self.configs = {}
        with open(fh) as config_file:
            for line in config_file:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                key, value = line.split('=', 1)
                self.configs[key.strip()] = value.strip()

    def getValue(self, value):
        return self.configs.get(value)

    def reference_blast_db(self):
        prefix = self.getValue('ReferenceBlastDB')
        legacy = self.getValue('G38path')
        if prefix and legacy and prefix != legacy:
            raise ValueError('ReferenceBlastDB and G38path specify different database prefixes')
        if not (prefix or legacy):
            raise ValueError('Set ReferenceBlastDB to the reference BLAST database prefix')
        return prefix or legacy


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description='Print the Part2 reference BLAST database prefix')
    parser.add_argument('config', help='Part2 configuration file')
    args = parser.parse_args()
    try:
        print(Config(args.config).reference_blast_db())
    except (OSError, ValueError) as error:
        parser.exit(2, f'{args.config}: {error}\n')
