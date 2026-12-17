#!/usr/bin/env bash
# Подключение к кластеру DANA. Требует университетскую сеть или VPN.
# Если в ~/.ssh/config нет хоста dana, скрипт предложит его создать.
set -euo pipefail

HOSTALIAS=dana
USER_DANA=${USER_DANA:-vadim.gvozdev}
HOSTNAME_DANA=ciai.mbzuai.ac.ae  # cscc.* resolves but port 22 is closed (05.12.2026)
KEY="$HOME/.ssh/id_ed25519_dana"

if ! ssh -G "$HOSTALIAS" 2>/dev/null | grep -qi "^hostname $HOSTNAME_DANA"; then
    printf 'В ~/.ssh/config нет записи "%s". Добавляю.\n' "$HOSTALIAS"
    mkdir -p "$HOME/.ssh"; chmod 700 "$HOME/.ssh"
    cat >> "$HOME/.ssh/config" <<CFG

Host $HOSTALIAS
    HostName $HOSTNAME_DANA
    User $USER_DANA
    IdentityFile $KEY
    ServerAliveInterval 60
    ServerAliveCountMax 10
CFG
    chmod 600 "$HOME/.ssh/config"
fi

if [ ! -f "$KEY" ]; then
    printf '\nКлюч %s не найден, создаю (passphrase можно оставить пустой).\n' "$KEY"
    ssh-keygen -t ed25519 -f "$KEY" -C "dana:$USER_DANA"
fi

if ! ssh -o BatchMode=yes -o ConnectTimeout=10 "$HOSTALIAS" true 2>/dev/null; then
    printf '\nВход по ключу пока не работает.\n'
    printf 'Введите пароль учётной записи DANA, чтобы установить публичный ключ.\n'
    ssh-copy-id -i "$KEY.pub" "$HOSTALIAS"
fi

printf '\nПроверка входа по ключу:\n'
ssh -o BatchMode=yes -o ConnectTimeout=10 "$HOSTALIAS" 'hostname; whoami; pwd; sinfo -s -p cscc-cpu-p 2>/dev/null | head -3'
printf '\nОткрываю интерактивную сессию DANA. Для выхода: exit.\n'
exec ssh -t -o PasswordAuthentication=no -o KbdInteractiveAuthentication=no "$HOSTALIAS"
